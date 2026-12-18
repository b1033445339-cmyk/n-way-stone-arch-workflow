# N-Way Stone Rib Arch Workflow

A Rhino 8 and Grasshopper workflow for comparing irregular stone arches whose branches meet at a shared crown. Each design revision regenerates the solid, self-weight, compression network and joint cuts. The results identify which joint and horizontal load direction govern pressure and sliding deficit.

Companion material for **A Parametric Workflow for the Design and Feedback Evaluation of Irregular N-Way Stone Rib Arches**, CAADRIA 2027 Contribution #262, by Zhifan Bai, Tao Zhou and Shixing Liu.

## Run the default example

1. Use Rhino 8, Grasshopper Python 3, KangarooSolver, NumPy, SciPy, COMPAS 2.15.1 and COMPAS TNA 0.7.0. Set Rhino to metres with an absolute tolerance of 0.001 m.
2. Open [NWayStoneArch.gh](grasshopper/NWayStoneArch.gh). The bilingual canvas contains all 12 scripts and starts with H3 at **kₕ = 0.43**. The [component sources](scripts/) and [interfaces](docs/SCRIPT_INTERFACES.md) support inspection or rebuilding.
3. Read the stage reports in order. Stages 01–03 generate geometry, self-weight and the hanging reference form. Stage 04 checks the selected compression network. Review its diagnostics before using sections (05), stone blocks (06) and joint results (07A–07F).
4. For H3 at kₕ = 0.43, the paper reports 32 blocks, 31 joints and 240 sampled directions. Peak sliding deficit is **24.654 kN** at A1–J5, 134°. Peak pressure is **0.660 MPa** at A3–J6, 126°. The peaks occur in different load cases.

## Compare cases

[Inputs](examples/paper_cases.json) · [27 reference runs](examples/CAADRIA_262_load_cases.csv) · [Methods and verification](docs/PROVENANCE.md) · [File checksums](SHA256SUMS.json)

- Set all inputs for one case together. Preserve the pairing of angles and spans. Use the same crown radius and top slope in stages 01 and 06. Recompute from stage 01 after changing geometry.
- H0–H3 share a five-way plan. H0 and H1 both have H = 5.75 m. At a crown depth of 0.25 m (H0), 24 of 780 edge samples lie outside the solid, all on A5. H0 stops at stage 04 before joint assessment. Increase CrownDepth to 0.75 m (H1) and rerun from 01. All 780 samples now lie inside. Keep this depth for H2 and H3 and lower H to 5.40 and 5.20 m, respectively. N3, N4 and N6 use different plans. N6 uses a 0.20 m crown fillet.
- For each completed geometry, enter **0.35**, **0.43** and **0.51** one at a time in the horizontal coefficient panel. Keep the geometry fixed during that sweep. The CSV also includes nine additional runs for H1–H3 at 0.43 with different network and sampling resolutions.
- Compare the two peaks and their locations separately. A positive deficit flags a joint for review. Check opening independently even when the deficit is zero.

## 中文使用说明

在 Rhino 8 中设置米制和 0.001 m 绝对容差，准备上述依赖后打开 [GH 文件](grasshopper/NWayStoneArch.gh)。双语画布已嵌入 12 个电池脚本。默认算例为 H3，水平荷载系数为 0.43。论文参考结果为 32 块石材、31 道接缝、240 个荷载方向。最大滑移缺额为 24.654 kN（A1–J5，134°），最大压力为 0.660 MPa（A3–J6，126°）。

从[算例参数](examples/paper_cases.json)中选取一整套输入，按顺序配对方位角和跨度。几何变化后从 01 重算。H0 与 H1 的拱顶高度均为 5.75 m。H0 的拱顶厚度为 0.25 m，780 次采样中有 24 次越界，均在 A5 分支，计算止于 04。将拱顶厚度增至 0.75 m 后重算，H1 的全部采样点均在实体内。H2、H3 保持该厚度，依次将高度降至 5.40、5.20 m。其余六个方案分别输入 0.35、0.43 和 0.51，逐档比较接缝压力、滑移缺额、控制位置及荷载方向。H1、H2 和 H3 另有九组离散设置复算，合计 [27 组结果](examples/CAADRIA_262_load_cases.csv)。计算条件与结果解释见[核验说明](docs/PROVENANCE.md)。

## Permission

The [custom licence](LICENSE.txt) allows downloading, keeping a local copy, configuring inputs and running the tool for your own work. Redistribution, republication, sublicensing and publication of modified versions require separate permission.

允许下载、保存本地副本、设置输入参数并运行工具。再分发、重新发布、转授权或发布修改版本须另行取得许可。完整条款见[许可文件](LICENSE.txt)。
