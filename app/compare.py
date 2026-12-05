"""两谱对比：同一组定位 m/z 在两份轮廓谱中的相对峰高、比值与变化倍数。

用途：Task 2（峰与钠盐浓度是否有关）的谱内比值是"每份谱各自归一化后"的比值，
本工具把这一步从手工读 PDF 变成可重复的命令行计算，并直接给出谱内比值的变化倍数。

用法：
    python compare.py A.txt B.txt --locators locators.csv --output ..\\data --prefix sodium_TXT \\
        --labels "NaCl 1.5 mM" "NaCl 5 mM" --ratios "554.14348/621.28518,554.14348/510.17959"

定位点文件：CSV（取第一列，自动跳过表头）或每行一个数字的文本。
输出：
    <prefix>_comparison.csv   每个定位点的实测 m/z、校正峰高、相对本谱基峰 %
    <prefix>_comparison.json  含基峰、比值与说明结构的完整记录
    <prefix>_comparison.md   便于粘贴进报告/README 的 Markdown 表

口径（与 deconvolution.py 一致）：
    * 基线用 301 点第 15 百分位滤波，负值截零；
    * 峰高取"基线校正后、定位点 ±window 内的最高点"；
    * 相对峰高 = 该峰高 / 本谱基线校正后的最大峰高 × 100；
    * 比值变化倍数 = B 谱内比值 / A 谱内比值。
本工具只做峰高读数，不做解卷积；两份谱必须各自独立归一化，不能比较绝对强度。
"""

from __future__ import annotations

import argparse
import csv
import io
import json
import sys
from pathlib import Path

import numpy as np

# 兼容"嵌入版 Python"：带 ._pth 的解释器不会把脚本目录放进 sys.path。
sys.path.insert(0, str(Path(__file__).resolve().parent))

from deconvolution import percentile_filter, read_spectrum  # noqa: E402

VERSION = '1.0.0'


def load_locators(path: Path) -> list[float]:
    values: list[float] = []
    for line in path.read_text(encoding='utf-8-sig').splitlines():
        stripped = line.strip()
        if not stripped or stripped.startswith('#'):
            continue
        field = stripped.split(',')[0].strip()
        try:
            values.append(float(field))
        except ValueError:
            continue  # 表头行
    if not values:
        raise ValueError(f'{path} 里没有可用的 m/z 定位点。')
    return values


def corrected_spectrum(text: str) -> tuple[np.ndarray, np.ndarray]:
    positions, intensity = read_spectrum(text)
    size = min(301, len(intensity) // 2 * 2 - 1)
    baseline = percentile_filter(np.maximum(intensity, 0), percentile=15, size=size, mode='nearest')
    corrected = np.maximum(intensity - baseline, 0)
    return positions, corrected


def locate(positions: np.ndarray, corrected: np.ndarray, locator: float, window: float) -> tuple[float, float]:
    selection = np.abs(positions - locator) <= window
    if not selection.any():
        return float('nan'), float('nan')
    index = int(np.argmax(np.where(selection, corrected, -1.0)))
    return float(positions[index]), float(corrected[index])


def compare(a_text: str, b_text: str, locators: list[float], window: float,
            labels: tuple[str, str], ratios: list[tuple[float, float]]) -> dict:
    pos_a, corr_a = corrected_spectrum(a_text)
    pos_b, corr_b = corrected_spectrum(b_text)
    scale_a, scale_b = float(corr_a.max()), float(corr_b.max())
    if scale_a <= 0 or scale_b <= 0:
        raise ValueError('至少一份谱在基线校正后没有正信号。')

    table = []
    for locator in locators:
        mz_a, h_a = locate(pos_a, corr_a, locator, window)
        mz_b, h_b = locate(pos_b, corr_b, locator, window)
        pct_a = h_a / scale_a * 100 if np.isfinite(h_a) else float('nan')
        pct_b = h_b / scale_b * 100 if np.isfinite(h_b) else float('nan')
        table.append({
            'locator_mz': locator,
            'observed_mz_a': mz_a,
            'height_a': h_a,
            'relative_percent_a': pct_a,
            'observed_mz_b': mz_b,
            'height_b': h_b,
            'relative_percent_b': pct_b,
            'ratio_b_over_a': (pct_b / pct_a) if (np.isfinite(pct_a) and pct_a > 0) else float('nan'),
        })

    by_locator = {round(row['locator_mz'], 5): row for row in table}
    ratio_rows = []
    for numerator, denominator in ratios:
        row_n = by_locator.get(round(numerator, 5))
        row_d = by_locator.get(round(denominator, 5))
        if not row_n or not row_d:
            continue
        value_a = row_n['relative_percent_a'] / row_d['relative_percent_a']
        value_b = row_n['relative_percent_b'] / row_d['relative_percent_b']
        ratio_rows.append({
            'ratio': f'I({numerator:g})/I({denominator:g})',
            'value_a': value_a,
            'value_b': value_b,
            'fold_change': value_b / value_a if value_a else float('nan'),
        })

    index_max_a = int(np.argmax(corr_a))
    index_max_b = int(np.argmax(corr_b))
    warnings = []
    for row in table:
        if not np.isfinite(row['relative_percent_a']) or not np.isfinite(row['relative_percent_b']):
            warnings.append(f"定位点 {row['locator_mz']:g} 在 ±{window} Da 内缺少数据，已记为缺失。")
    return {
        'version': VERSION,
        'labels': {'a': labels[0], 'b': labels[1]},
        'settings': {'window_da': window, 'normalisation': '本谱基线校正后的最大峰 = 100%'},
        'base_peak': {
            'a': {'mz': float(pos_a[index_max_a]), 'height': scale_a},
            'b': {'mz': float(pos_b[index_max_b]), 'height': scale_b},
        },
        'rows': table,
        'ratios': ratio_rows,
        'warnings': warnings,
        'note': ('比值只在同一份谱内部计算，用于抵消"各谱单独归一化"的影响；'
                 '不代表浓度、摩尔分数或结合常数。'),
    }


def table_csv(result: dict) -> str:
    buffer = io.StringIO(newline='')
    columns = ['locator_mz', 'observed_mz_a', 'relative_percent_a', 'observed_mz_b', 'relative_percent_b', 'ratio_b_over_a']
    digits = {'locator_mz': 5, 'observed_mz_a': 4, 'relative_percent_a': 3,
              'observed_mz_b': 4, 'relative_percent_b': 3, 'ratio_b_over_a': 3}
    writer = csv.writer(buffer)
    writer.writerow(columns)
    for row in result['rows']:
        line = []
        for key in columns:
            value = row[key]
            line.append(f'{value:.{digits[key]}f}' if isinstance(value, float) and np.isfinite(value) else '')
        writer.writerow(line)
    return buffer.getvalue()


def table_markdown(result: dict) -> str:
    a, b = result['labels']['a'], result['labels']['b']
    lines = [f'| 定位 m/z | {a}：实测 m/z | {a}：相对峰高 % | {b}：实测 m/z | {b}：相对峰高 % | 比值 B/A |',
             '|---|---|---|---|---|---|']
    for row in result['rows']:
        def fmt(value, digits=2):
            return '' if not np.isfinite(value) else f'{value:.{digits}f}'
        lines.append(f"| {row['locator_mz']:.5f} | {fmt(row['observed_mz_a'], 4)} | {fmt(row['relative_percent_a'])} | "
                     f"{fmt(row['observed_mz_b'], 4)} | {fmt(row['relative_percent_b'])} | {fmt(row['ratio_b_over_a'], 3)} |")
    if result['ratios']:
        lines += ['', '| 谱内比值 | ' + a + ' | ' + b + ' | 变化倍数 |', '|---|---|---|---|']
        for row in result['ratios']:
            lines.append(f"| {row['ratio']} | {row['value_a']:.3f} | {row['value_b']:.3f} | {row['fold_change']:.1f}× |")
    lines += ['', f"基峰：{a} = {result['base_peak']['a']['mz']:.4f}；{b} = {result['base_peak']['b']['mz']:.4f}。",
              '', '> 比值只在同一份谱内部计算；不代表浓度、摩尔分数或结合常数。']
    return '\n'.join(lines) + '\n'


def parse_ratios(text: str) -> list[tuple[float, float]]:
    pairs = []
    for chunk in text.split(','):
        chunk = chunk.strip()
        if not chunk:
            continue
        numerator, denominator = chunk.split('/')
        pairs.append((float(numerator), float(denominator)))
    return pairs


def main() -> int:
    parser = argparse.ArgumentParser(description='比较两份轮廓谱在给定 m/z 定位点上的相对峰高')
    parser.add_argument('spectrum_a', type=Path)
    parser.add_argument('spectrum_b', type=Path)
    parser.add_argument('--locators', type=Path, required=True, help='定位点文件（CSV 第一列或每行一个数字）')
    parser.add_argument('--output', type=Path, default=Path('.'), help='输出目录')
    parser.add_argument('--prefix', default='comparison', help='输出文件前缀')
    parser.add_argument('--labels', nargs=2, default=None, metavar=('A', 'B'), help='两份谱的显示名')
    parser.add_argument('--window', type=float, default=0.35, help='定位窗口 / Da（默认 0.35）')
    parser.add_argument('--ratios', default='', help='需要计算的谱内比值，如 "554.14348/621.28518,554.14348/510.17959"')
    args = parser.parse_args()

    if not 0.02 <= args.window <= 2.0:
        print('错误：--window 需在 0.02–2.0 Da 之间。')
        return 2
    locators = load_locators(args.locators)
    labels = tuple(args.labels) if args.labels else (args.spectrum_a.name, args.spectrum_b.name)
    ratios = parse_ratios(args.ratios)

    result = compare(args.spectrum_a.read_text(encoding='utf-8-sig'),
                     args.spectrum_b.read_text(encoding='utf-8-sig'),
                     locators, args.window, labels, ratios)

    args.output.mkdir(parents=True, exist_ok=True)
    (args.output / f'{args.prefix}_comparison.csv').write_text(table_csv(result), encoding='utf-8-sig', newline='')
    (args.output / f'{args.prefix}_comparison.json').write_text(json.dumps(result, ensure_ascii=False, indent=2), encoding='utf-8')
    markdown = table_markdown(result)
    (args.output / f'{args.prefix}_comparison.md').write_text(markdown, encoding='utf-8')

    print(markdown)
    for warning in result['warnings']:
        print('警告：' + warning)
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
