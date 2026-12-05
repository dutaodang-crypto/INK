"""快速自检：不需要大样品，几秒内验证算法关键性质与输入校验。

用法（在本文件夹内）：
    python selftest.py
    python selftest.py --verbose

覆盖：
    1. 组成质量与系列步长（与报告表格一致）
    2. 天然同位素包络的位置（⁶Li 负侧、⁸⁷Rb、⁴¹K、³⁷Cl 的 ±2 Th 卫星）
    3. 候选库的化学边界（含氯/纯盐簇可生成，越界组成不可生成）
    4. 输入校验（重复坐标、非有限值、点太少、非正 m/z 均拒绝）
    5. 完全同质量 1+ / 2+ 包络的拆分（对应 data/algorithm_validation.json 的记录）
    6. 倍频伪峰提示（1/2 关系不删除、只提示）

退出码：0 全部通过；1 有失败项。
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

from deconvolution import (  # noqa: E402
    ATOM, HIS, ISOTOPES, Composition, analyze, envelope, library, read_spectrum,
)

results: list[tuple[str, bool, str]] = []


def check(name: str, passed: bool, detail: str = '') -> None:
    results.append((name, passed, detail))


def close(got: float, want: float, tol: float) -> bool:
    return abs(got - want) <= tol


def in_library(n: int, metal: str, k: int, c: int, h: int, z: int, include_chloride: bool = True) -> bool:
    for comp in library(metal=metal, maximum_charge=2, maximum_histidine=12, include_chloride=include_chloride):
        if (comp.histidine, comp.metals, comp.chloride, comp.hydrogen, comp.charge) == (n, k, c, h, z):
            return True
    return False


def has_line(composition: Composition, offset: float, tol: float = 0.012) -> bool:
    positions, _ = envelope(composition)
    return bool(np.any(np.abs(positions - (composition.reference_mz + offset)) <= tol))


def gaussian_spectrum(peaks, low=200.0, high=1000.0, step=0.05, sigma=0.05):
    positions = np.arange(low, high + 1e-9, step)
    intensity = np.zeros_like(positions)
    for center, height in peaks:
        intensity += height * np.exp(-0.5 * ((positions - center) / sigma) ** 2)
    return positions, intensity


def as_text(positions, intensity) -> str:
    return '\n'.join(f'{mz:.4f} {height:.6f}' for mz, height in zip(positions, intensity))


def test_masses() -> None:
    cases = [
        ((4, 'Na', 0, 0, 1, 1), 621.28518, '[4His+H]+'),
        ((3, 'Na', 4, 0, -3, 1), 554.14348, '[3His+4Na-3H]+'),
        ((3, 'Na', 1, 0, 0, 1), 488.19765, '[3His+Na]+'),
        ((1, 'Cs', 3, 1, -1, 1), 587.74631, '[His+3Cs+Cl-H]+'),
        ((0, 'Cs', 4, 3, 0, 1), 636.52782, '[4Cs+3Cl]+ (纯盐簇)'),
    ]
    for formula, want, label in cases:
        got = Composition(formula[0], formula[1], formula[2], formula[3], formula[4], formula[5]).reference_mz
        check(f'组成质量 {label}', close(got, want, 5e-5), f'{got:.5f} vs {want:.5f}')
    step = (Composition(3, 'Na', 2, 0, -1, 1).reference_mz - Composition(3, 'Na', 1, 0, 0, 1).reference_mz)
    check('Na 替换 H 的步长 = 21.981944', close(step, ATOM['Na'] - ATOM['H'], 1e-6), f'{step:.6f}')
    check('His 单元质量 = 155.06948', close(HIS, 155.06947654, 1e-6), f'{HIS:.6f}')


def test_isotopes() -> None:
    check('⁶Li 负侧卫星 (-1.00088 Th)', has_line(Composition(3, 'Li', 1, 0, 0, 1), -1.00088), '')
    check('⁸⁷Rb 正侧卫星 (+1.99739 Th)', has_line(Composition(3, 'Rb', 1, 0, 0, 1), 1.99739), '')
    check('⁴¹K 正侧卫星 (+1.99812 Th)', has_line(Composition(3, 'K', 1, 0, 0, 1), 1.99812), '')
    check('³⁷Cl 正侧卫星 (+1.99705 Th)', has_line(Composition(3, 'Na', 5, 1, -3, 1), 1.99705), '')
    check('C-13 卫星 (+1.00335 Th)', has_line(Composition(4, 'Cs', 0, 0, 1, 1), 1.00335), '')
    abundance = dict((element, dict(((nominal, value) for nominal, _, value in ISOTOPES[element])) )
                     for element in ('Cl', 'Rb', 'Li'))
    check('Cl 35/37 丰度 = 75.76/24.24', close(abundance['Cl'][2], 0.2424, 1e-6), f"{abundance['Cl'][2]:.4f}")
    check('Rb 85/87 丰度 = 72.17/27.83', close(abundance['Rb'][2], 0.2783, 1e-6), f"{abundance['Rb'][2]:.4f}")
    check('Li 7/6 丰度 = 92.41/7.59', close(abundance['Li'][-1], 0.0759, 1e-6), f"{abundance['Li'][-1]:.4f}")


def test_library() -> None:
    check('含氯混合簇可生成 [3His+5Na+Cl-3H]+', in_library(3, 'Na', 5, 1, -3, 1), '')
    check('纯盐簇可生成 [4Cs+3Cl]+', in_library(0, 'Cs', 4, 3, 0, 1), '')
    check('纯盐簇可生成 [5Cs+4Cl]+', in_library(0, 'Cs', 5, 4, 0, 1), '')
    check('含氯候选在关闭后不再生成', not any(c.chloride for c in library(metal='Na', maximum_charge=2,
                                                                        maximum_histidine=4, include_chloride=False)), '')
    check('越界组成（His 数超限）不生成', not in_library(13, 'Na', 1, 0, 0, 1), '')
    check('越界组成（每个 His 失两个质子）不生成', not in_library(2, 'Na', 0, 0, -2, 1), '')
    check('电荷边界（z=2 允许，z=3 默认不允许）', in_library(6, 'Na', 0, 0, 2, 2) and not in_library(6, 'Na', 0, 0, 3, 3), '')


def test_input_validation() -> None:
    good = '\n'.join(f'{200 + index} {index + 1}' for index in range(12))
    read_spectrum(good)  # 不应抛异常
    cases = {
        '重复坐标被拒绝': '\n'.join(f'{200 + index // 2} {index + 1}' for index in range(12)),
        '非有限值被拒绝': '\n'.join('200 nan' if index == 3 else f'{200 + index} {index + 1}' for index in range(12)),
        '点太少被拒绝': '\n'.join(f'{200 + index} {index + 1}' for index in range(5)),
        '非正 m/z 被拒绝': '\n'.join(('0 1' if index == 0 else f'{200 + index} {index + 1}') for index in range(12)),
    }
    for label, text in cases.items():
        try:
            read_spectrum(text)
            check(label, False, '没有抛出异常')
        except ValueError:
            check(label, True, '')
    try:
        analyze('\n'.join(f'{200 + index} {index + 1}' for index in range(12)), metal='Fe')
        check('非法金属被拒绝', False, '没有抛出异常')
    except ValueError:
        check('非法金属被拒绝', True, '')
    good = '\n'.join(f'{200 + index} {index + 1}' for index in range(12))
    for label, kwargs in [
        ('字符串 include_chloride="false" 被拒绝', dict(include_chloride='false')),
        ('布尔 maximum_charge=True 被拒绝', dict(maximum_charge=True)),
        ('字符串 minimum_percent 被拒绝', dict(minimum_percent='0.8')),
        ('None 的 mass_offset_ppm 被拒绝', dict(mass_offset_ppm=None)),
        ('非整数 maximum_charge 被拒绝', dict(maximum_charge=1.5)),
    ]:
        try:
            analyze(good, metal='Na', **kwargs)
            check(label, False, '没有抛出异常')
        except ValueError:
            check(label, True, '')
        except TypeError as error:
            check(label, False, f'抛出 TypeError: {error}')
    try:
        analyze(as_text(*gaussian_spectrum([(554.14, 1000.0)])), metal='Na', include_chloride=0)
        check('include_chloride=0 等价于 False', True, '')
    except ValueError as error:
        check('include_chloride=0 等价于 False', False, str(error))


def test_isobaric() -> None:
    """两份完全同质量的包络：1+ 三聚体与 2+ 六聚体，输入 1000 / 650。"""
    one_plus = Composition(3, 'Na', 4, 0, -3, 1)
    two_plus = Composition(6, 'Na', 8, 0, -6, 2)
    if abs(one_plus.reference_mz - two_plus.reference_mz) > 1e-9:
        check('同质量前提', False, '两个组成的理论 m/z 不重合')
        return
    positions = np.arange(540.0, 600.0 + 1e-9, 0.005)
    profile = np.zeros_like(positions)
    for composition, amplitude in ((one_plus, 1000.0), (two_plus, 650.0)):
        peaks_mz, probabilities = envelope(composition)
        for mz, probability in zip(peaks_mz, probabilities):
            if 540.0 <= mz <= 600.0:
                profile += amplitude * probability * np.exp(-0.5 * ((positions - mz) / 0.04) ** 2)
    result = analyze(as_text(positions, profile), metal='Na', filename='synthetic_isobar.txt')
    recovered = {component['label']: component['fitted_height_sum'] for component in result['components']}
    a = recovered.get('[3His+4Na-3H]1+')
    b = recovered.get('[6His+8Na-6H]2+')
    check('同质量 1+ / 2+ 同时被报告', a is not None and b is not None, f'报告组分 {result["summary"]["reported_components"]} 个')
    if a is not None and b is not None:
        check('1+ 幅度恢复在 ±5% 内（输入 1000）', close(a, 1000.0, 50.0), f'{a:.2f}')
        check('2+ 幅度恢复在 ±5% 内（输入 650）', close(b, 650.0, 32.5), f'{b:.2f}')
        check('1+ 幅度大于 2+（幅度顺序正确）', a > b, f'{a:.1f} vs {b:.1f}')


def test_harmonic() -> None:
    """300.64 与 601.28 成 1/2 关系，应出现在 harmonic_candidates 里，且不被删除。"""
    positions, intensity = gaussian_spectrum([(601.28, 1000.0), (300.64, 150.0)])
    result = analyze(as_text(positions, intensity), metal='Na', filename='synthetic_harmonic.txt')
    children = [item['child_mz'] for item in result['harmonic_candidates']]
    check('倍频伪峰被提示（1/2 关系）', any(abs(child - 300.64) <= 0.05 for child in children),
          f"提示 {[round(child, 2) for child in children]}")
    kept = any(abs(peak['mz'] - 300.64) <= 0.02 for peak in result['peaks'])
    check('倍频峰只提示、不被删除', kept, '')


def main() -> int:
    parser = argparse.ArgumentParser(description='HisMS 快速自检')
    parser.add_argument('--verbose', action='store_true', help='打印每一项的细节')
    args = parser.parse_args()

    test_masses()
    test_isotopes()
    test_library()
    test_input_validation()
    test_isobaric()
    test_harmonic()

    passed = sum(1 for _, ok, _ in results if ok)
    failed = len(results) - passed
    for name, ok, detail in results:
        if ok and not args.verbose:
            continue
        print(f"{'PASS' if ok else 'FAIL'}  {name}" + (f'  [{detail}]' if detail else ''))
    print()
    print(f'自检：{passed}/{len(results)} 项通过' + ('' if not failed else f'，{failed} 项失败'))
    return 0 if failed == 0 else 1


if __name__ == '__main__':
    raise SystemExit(main())
