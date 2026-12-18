# Reference cases and verification

## Inputs and loads

[paper_cases.json](../examples/paper_cases.json) lists seven geometries. The shared settings supply one scalar HorizontalLoadRatio. For the three reference runs, vary only that input within each geometry. The default is 0.43.

The coefficients come from [FEMA P695, Appendix A, Table A-4C](https://nehrpsearch.nist.gov/static/files/FEMA/fema_p695.pdf#page=287). For each of 22 far-field record pairs, take the larger of the two as-recorded horizontal peak accelerations in units of g. Sort these 22 values and interpolate linearly at one-based ranks 1 + 21p, for p = 0.25, 0.50 and 0.75. The resulting coefficients are **0.35, 0.43 and 0.51**. They define sensitivity scenarios for this sample. Site-specific seismic assessment requires additional information.

A horizontal inertial force of magnitude kₕW acts opposite the base acceleration for a nodal weight W. The direction starts at +X and increases anticlockwise in plan as viewed from +Z. Stage 07B fixes the self-weight network geometry and intersections with joint planes. A minimum-norm correction to edge force vectors balances free nodes. Loads assigned to supports enter local reactions. Joint forces are mapped at the fixed intersections.

## Reading the results

The [CSV](../examples/CAADRIA_262_load_cases.csv) contains one row per combination of geometry, load coefficient and resolution. Angles are degrees. A1–J5 means the fifth joint from the crown on branch 1. Joint numbers are local to each segmentation. Blank deficit locations and directions indicate that no joint had a positive deficit. Pressure and deficit are maximised independently.

| Cases | Coefficients | Resolution | Rows |
| --- | --- | --- | ---: |
| H1, H2, H3, N3, N4, N6 | 0.35, 0.43, 0.51 | 12 segments, 70,000 samples, axis cap 72 | 18 |
| H1, H2, H3 | 0.43 | 12 segments, 280,000 samples, axis cap 144 | 3 |
| H1, H2, H3 | 0.43 | 24 segments, 70,000 samples, axis cap 72 | 3 |
| H1, H2, H3 | 0.43 | 24 segments, 280,000 samples, axis cap 144 | 3 |

H0 and H1 differ only in CrownDepth (0.25 and 0.75 m). Stage 04 evaluates 13 points on each of 60 edges, counting shared endpoints once per incident edge. H0 has 24 outside evaluations on A5, with a maximum distance of 31.52 mm to the solid. H1 has none. Joint assessment starts with H1, so the CSV contains no H0 rows.

To reproduce the resolution study, set DEFAULT_SEGMENTS_PER_ARCH, DEFAULT_TARGET_SAMPLES and DEFAULT_MAX_GRID_AXIS in a local copy of stage 02 and recompute downstream stages. The sample count is a target. For Table 3, compare H1, H2 and H3 at each resolution. Divide peak_pressure_MPa by 19.26 MPa and multiply by 100 before rounding to two decimals. At both volume sampling densities, H3 has a lower maximum sliding deficit than H2 with 12 segments per branch and a higher one with 24. The lowest normalised peak contact pressure shifts from H2 to H1.

## Calculation records

The reference calculations used the component functions in Rhino 8 with metres and a 0.001 m tolerance. H1–H3, N3 and N4 use archived network, weight and joint inputs to hold the geometry constant across load levels. N6 and the additional resolution runs regenerate the upstream geometry. Small changes in the generated network or cuts can affect the reported peaks. The CSV records these calculations independently of opening the saved canvas.

A 5° sweep locates candidate peaks for each joint. An initial ±5° window is refined at 1° and extended if a peak lies on its boundary. A separate full 360-direction check at 1° for the nine reference H1–H3 combinations reproduced both extrema, their associated joints and directions where defined, and counts of positive-deficit joints.

## Interpretation

For tangential force T and compressive normal force N, the sliding deficit in kN is **D = max(0, 1.5 T − 0.55 N)** for these cases. It measures the shortfall against a factored friction check. A positive deficit alone does not establish slip. A zero deficit can coexist with partial contact. The model omits grout adhesion and pin resistance.

The mapping does not enforce force and moment equilibrium on every block or track redistribution due to block motion. The effect on pressures, deficits and design rankings remains unquantified. Independent block analysis and physical tests would be needed to investigate these effects.

## 中文说明

三档水平荷载系数取自 FEMA P695 表 A-4C 中 22 对远场记录。每对取两个原始水平分量中较大的峰值加速度，除以重力加速度后排序并求四分位数。加载时固定自重受压网络几何及其与接缝的交点，修正边力向量以满足自由节点的力平衡。

H0 与 H1 仅拱顶厚度不同。04 对 60 条边逐边采样，每边 13 次，共享端点按边计数。H0 的 24 次越界均在 A5，最大越界距离为 31.52 mm。H1 的 780 次采样均位于实体内。接缝评估从 H1 开始。

每行对应一种几何、荷载系数和离散设置。表 3 按相同设置比较 H1、H2 和 H3。将峰值接触压力（MPa）除以 19.26 MPa 后换算为百分比，再保留两位小数。两档采样密度下，每分支 12 段时 H3 的最大滑移缺额低于 H2，24 段时则高于 H2。归一化峰值接触压力最低的方案由 H2 变为 H1。接缝从冠部向支座编号，分块改变后同一编号可能对应不同位置。缺额为零时，控制接缝与方向留空。缺额与压力分别取峰值。正缺额表示计入安全系数后的抗滑需求超过假定摩擦抗力，不能据此推算滑移量或销钉受力。零缺额仍可能伴随局部张开。

H1–H3、N3 和 N4 使用存档的网络、节点自重和接缝输入。N6 和九组离散设置复算重新生成上游几何。九组五向拱参考工况另经全周 1° 扫描核对。逐块力与力矩平衡、接触变化引起的内力重分配及其对方案排序的影响仍需独立验证。
