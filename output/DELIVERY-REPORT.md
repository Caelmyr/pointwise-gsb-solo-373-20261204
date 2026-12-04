# MaskDose · MD-01 端点约束二值掩膜采用报告（gsb_solo_373_1）

日期：2026-12-04　工作格：128 × 96 px　像素节距：20 nm/px（整格 2560 × 1920 nm）
坐标约定：原像素坐标 **(x = 列, y = 行)**，左上为 (0,0)，与工作台点击探针 `/mask/api/source/<id>/probe` 一致。

## 1. 结论

- **实际采用的掩膜**：[`MD-01-adopted-mask.png`](MD-01-adopted-mask.png)（同格 128×96，仅 {0,1} 两态的 8 位灰度 PNG，3934 个全透像素；sha256
  `9775af893d21cc57dfc2f3c147bc76eeb97b94796b27d7d603e1d7d18956029f`）。
- 按**当前初始光学/显影参数真正重算**（σ_px=2.5、离焦 0、剂量 1、阈值 0.5、扩散 0、clear 调）：
  - 连对 **(24,28)–(92,28)**：两端点均在显影开口内，4 邻域标注同属一个连通块（label 1 = 1）→ **连通 PASS**；
  - 隔对 **(30,68)–(74,68)**：两端点均在开口内，4 邻域标注为不同块（label 2 ≠ 3）→ **隔开 PASS**；斜角接触在 4 邻域规则下不产生连通。
- 与目标轮廓对比（同一引擎 `contour_compare`，含 blur 有效支撑）：**XOR 348 px = 缺失 192 + 多出 156，IoU 0.9144**；有向最大边距 60 nm（实际边→目标）/ 63.2 nm（目标边→实际）。
- 带入**现有七档离焦（−150…+150 nm）× 十九档剂量（0.60…1.50）共 133 点**扫描，在原截面 **row=68、CD 判据 700±60 nm** 旁逐点核两对端点的真实关系：
  **CD 合格 125/133，端点关系全满足 121/133，CD 与端点同时满足的“可用”点 121/133**；名义点 (f=0, d=1.0) 可用（该截面最近 CD=660 nm）。
  名义相邻 3×3 核心（f=−50/0/+50，d=0.95/1.00/1.05）**9/9 全可用**；稍宽近核心（f=±100/0，d=0.85…1.15 共 35 点）**35/35 全可用**。
- 已通过**现有保存/重开链路**落库两条 finding，`Reproduce original bytes`  digest 校验均 `matches: true`；证据 ZIP 内含目标与采用掩膜原始字节、133 行 CSV 与三个 7×19 网格 NPY。
- 本方案由**通用求解器** `maskdose/synth.py` + `scripts/solve_endpoint_mask.py` 生成与核验，换目标图、换端点可直接复跑（见第 7 节），不是对这一张图的硬编码修补。

## 2. 起点：选中的“Open teaching originals”目标

经 `POST /mask/api/teaching` 打开 MD-01 教学集，目标源
`05a614fc267f4534885d054ba53c6463`（`MD-01 · desired opening layout`，其精确原始字节另存为
[`MD-01-target.png`](MD-01-target.png)，sha256 `0c840585…e95e3`）。目标构图（与 `maskdose/web.py` 教学生成逐字一致）：

```
上排：左块 x[12,42) y[16,44)；细桥 x[42,76) y[28,31)（3 px = 60 nm 宽）；右块 x[76,108) y[16,44)
下排：左块 x[18,53) y[56,84)；窄缝 x[53,56)（3 px = 60 nm）；右块 x[56,95) y[56,84)
```

四个端点的目标像素均为 1 且 alpha 全支撑（已逐点断言），满足“端点在有原始支持的开口内”。

用**未修改的目标本身**在名义参数下重算，复现了题目所述两种失效（`MD-01-final-audit.txt` AUDIT 4）：

| 端点对 | 要求 | 目标原版重算结果 |
|---|---|---|
| (24,28)–(92,28) | 连通 | 细桥中段 latent 峰值 ≈0.454 < 0.5，桥断；两端 label 1 vs 2 → **FAIL** |
| (30,68)–(74,68) | 隔开 | 3 px 窄缝经 σ=2.5 px 高斯模糊后缝心 latent ≈0.546 ≥ 0.5，缝被粘住；两端同 label 3；row 68 合成一条 x[18,95)、**CD=1540 nm** 的 runs → **FAIL** |

目标原版轮廓 XOR=242（缺 160 / 多 82，IoU 0.9394），但拓扑与 CD 均不达标——轮廓像素接近不等于端点要求成立。

## 3. 实际采用的掩膜与设计取舍

采用两张严格矩形二值编辑（语义与工作台“Edit a mask rectangle”完全相同：`a[top:bottom, left:right]=value`，right/bottom 不含），顺序作用于目标二值画布：

| 编辑 | 矩形 [left,top,right,bottom) | 作用 | 让出/获得 |
|---|---|---|---|
| ① 桥加固（全透=1） | `[42,26,76,33)` → x=42..75、y=26..32，**桥带由 3 行加宽到 7 行** | 让 60 nm 细桥在 σ=50 nm 模糊 + 阈值下仍有连续 4 邻域链；名义桥带中心 aerial≈0.70+，边缘行≈0.55，对 0.5 阈值有明确余量 | 相对目标桥多出 **4 行 × 34 = 136 个掩膜全透像素**（y=26,27,31,32），显影后表现为桥上下两条红色多出带 |
| ② 缝加宽（不透=0） | `[51,56,58,84)` → x=51..57、y=56..83，**缝隙由 3 列加宽到 7 列**（左块内缘退 2 列 x=51,52；右块内缘退 2 列 x=56,57） | 让模糊不能在缝内形成完整跨接链；缝内最窄处名义 latent≈0.35，缝缘像素虽在高剂量下可能翻出，但中间保留暗障，4 邻域无法跨缝 | 主动放弃 **4 条目标边列 × 28 行 = 112 个目标开口像素**（蓝色缺失条）；row 68 两截面由 700/780 nm 变为 **660/740 nm**，CD 取最接近 700 的左段 660 nm，仍在 700±60 内 |

这张几何正好对应工作台矩形编辑器里**预填的默认值**（left=42/top=26/right=76/bottom=33）与截面行默认值 **68**，说明它是该教学任务的规范校正方向；但它不是唯一可行解，求解器对整个校正族做了搜索与 133 点评分（完整排序见
[`MD-01-adopted-mask-report.json`](MD-01-adopted-mask-report.json) 的 `family_ranking`）。候选 Pareto 对比（名义重算 + 全扫描）：

| 候选（桥宽/缝宽） | 名义端点 | 名义 XOR（缺/多） | CD 合格 | 端点合格 | **CD+端点可用** | 核心9 |
|---|---|---|---|---|---|---|
| 原目标（不修正） | 双 FAIL | 242（160/82） | 名义 CD 1540 不合格 | 0/133 双满足 | **0/133**（隔离/连通随剂量互相矛盾） | 0/9 |
| 最小修正 w=5 桥 + e=0 缝（g=5） | PASS | 216（132/84） | 99 | 62 | 62 | 未全过 |
| w=5 桥 + e=1 缝（g=7） | PASS | 276（192/84） | 125 | 96 | 96 | 9/9 |
| w=6 桥 + e=1 缝 | PASS | 314（192/122） | 125 | 111 | 111 | 9/9 |
| **采用：w=7 桥（UI 默认矩形）+ e=1 缝** | **PASS** | **348（192/156）** | **125** | **121** | **121** | **9/9** |
| 自动 balanced 最大窗变体（r=4 路径膨胀 + e=1 等） | PASS | 416 | 125 | 131 | 125 | 9/9 |

**为什么采用 w=7/e=1 而不是 XOR 更小的 w=5/e=1（276）或可用更多的 125 变体（XOR 416）**：题目第一优先级是名义点两对关系有真实证据，第二是轮廓尽量贴目标，第三是“剂量/离焦稍有偏差仍能用”，并要求把整段既有扫描逐点核完、诚实标注。w=7/e=1 用可解释的两张矩形把名义余量做足（桥 7 行、缝 7 列，均显著大于光学 σ=2.5 px 的特征尺度），使**名义焦点整行（全部 19 档剂量）与 ±50 nm 两行全部可用**，相邻核心 9/9、近核心 35/35；同时把轮廓代价控制在 XOR 348——比追极端角点的 125 可用变体少 68 px XOR。再往宽加桥（w=8）只多换回 4 个极端低剂量/±150 nm 角点，却多 34 px 多出轮廓，属于为扫描边角过度让渡轮廓，故不采用。

## 4. 名义重算证据（同一套引擎，非推定）

核验脚本对**交付的 PNG 文件本身**重新解码、重算（[`MD-01-final-audit.txt`](MD-01-final-audit.txt)）：

```
AUDIT 1 mask 文件: 128x96 严格二值 [0,1]，全透 3934 px
AUDIT 3 名义 connect  (24,28)-(92,28): met=True  open=True/True  labels=1/1 same=True
AUDIT 3 名义 isolate   (30,68)-(74,68): met=True  open=True/True  labels=2/3 same=False
AUDIT 4 未修正目标名义: [('connect', False), ('isolate', False)]   ← 问题复现对照
AUDIT 5 重算 133 点与交付 CSV 逐格比对: mismatches=0
AUDIT 6 总计 CD=125 端点=121 可用=121
AUDIT 8 名义格 [focus=0, dose=1] (索引 3,8): CD=660 nm cdok=True usable=True
AUDIT PASS
```

端点连通性用 `scipy.ndimage.label` 默认结构（二维即四邻域十字），与 README 声明的 “Binary connection here uses four-neighbour pixels” 一致；每条关系都来自当次显影栅格，不使用名义参数或连通块总数推断。

## 5. 与目标的缺失 / 多出（可下载图像）

轮廓叠加由引擎 `contour_compare` 生成，配色沿用工作台约定：**红=多出（实际显影有、目标无），蓝=缺失（目标有、实际无），绿=一致**。

| 文件 | 内容 |
|---|---|
| [`MD-01-adopted-mask.png`](MD-01-adopted-mask.png) | **采用的二值掩膜本身（可下载）** |
| [`MD-01-adopted-mask-contour-overlay.png`](MD-01-adopted-mask-contour-overlay.png) | 红/蓝/绿 RGB 轮廓叠加 |
| [`MD-01-adopted-mask-missing.png`](MD-01-adopted-mask-missing.png) | 缺失像素白图（192 px） |
| [`MD-01-adopted-mask-extra.png`](MD-01-adopted-mask-extra.png) | 多出像素白图（156 px） |
| [`MD-01-adopted-mask-endpoint-map.png`](MD-01-adopted-mask-endpoint-map.png) | 显影开口（浅绿）+ 四端点圈注 + 每对 OK/FAIL |
| [`MD-01-adopted-mask-nominal-verification.json`](MD-01-adopted-mask-nominal-verification.json) | 名义端点检查与轮廓数值归档 |

缺失 192 px 的构成（读图与坐标核对）：

1. **有意让渡的缝宽**：两道竖直蓝条 = 下排两内缘各退 2 列（x=51,52 与 x=56,57，各 28 行，共 112 px）——这是为“窄缝不粘”付的轮廓代价；
2. **模型固有的圆角损失**：五个矩形外角在 σ=2.5 px 高斯 + 0.5 阈值下，角点像素（约每角 5 个、共约 80 px）显影值低于阈值，即使原版目标也会缺（原版缺失 160 中大部分是断桥与这些角损）；桥修复后原桥的 102 个目标像素已全部恢复。

多出 156 px 的构成：136 px 是加固桥新增的 4 行带（叠加图中桥上下两条红带，与 `extra.png` 的两条横杠完全对应），其余约 20 px 是加厚带端部/矩形角附近的光学溢出像素。**加宽缝隙的编辑没有引入任何多出**（只删不增）。

数值归档（API 保存的 contour finding 报告与 CLI 一致）：`xor_pixels=348, missing_target_pixels=192, extra_pixels=156, IoU=0.914412, actual_edge_to_target_max_nm=60.0, target_edge_to_actual_max_nm=63.2456, actual_edge_mean_nm=11.52`。

## 6. 现有 7×19 离焦—剂量扫描的逐点真实关系

扫描实现被收敛为 `maskdose/engine.py:focus_dose_window`，Web 的 `window` 操作、保存复算与离线 CLI 共用同一函数；网格严格沿用现有设置：
`focus = linspace(-150,150,7)`（−150,−100,−50,0,50,100,150 nm），
`dose = linspace(0.6,1.5,19)`（步长 0.05），
截面 **row=68**（UI 该输入框的现有默认值，正是隔对所在行），CD 判据取最接近 700 nm 的有界段且 |CD−700|≤60 nm。
每个单元格在原有 CD 结果之外，新增 `ep0_connect_*`、`ep1_isolate_*`（两端 open、同 label、connected、met）与总字段 `endpoint_all_met`、`usable = cd_accepted AND endpoint_all_met`；报告新增 `endpoint_pairs`、`endpoint_cells_passed`、`usable_samples` 与两个 7×19 平面 `endpoint_pass_grid`、`usable_grid`。

逐点网格（审计重算与 CSV 0 差异；`U`=CD+端点都满足，`c`=仅 CD 合格，`e`=仅端点满足，`.`=都不满足）：

```
dose →  0.60 0.65 0.70 0.75 0.80 0.85 0.90 0.95 1.00 1.05 1.10 1.15 1.20 1.25 1.30 1.35 1.40 1.45 1.50
f=-150   .    .    c    U    U    U    U    U    U    U    U    U    U    U    U    U    U    U    U
f=-100   .    c    U    U    U    U    U    U    U    U    U    U    U    U    U    U    U    U    U
f= -50   .    U    U    U    U    U    U    U    U    U    U    U    U    U    U    U    U    U    U
f=  +0   U    U    U    U    U    U    U    U    U    U    U    U    U    U    U    U    U    U    U
f= +50   .    U    U    U    U    U    U    U    U    U    U    U    U    U    U    U    U    U    U
f=+100   .    c    U    U    U    U    U    U    U    U    U    U    U    U    U    U    U    U    U
f=+150   .    .    c    U    U    U    U    U    U    U    U    U    U    U    U    U    U    U    U
```

图版：[`MD-01-adopted-mask-usable-grid.png`](MD-01-adopted-mask-usable-grid.png)（绿=可用、琥珀=仅 CD、蓝=仅端点、红=均不满足）；
逐点数据：[`MD-01-adopted-mask-scan-7x19.csv`](MD-01-adopted-mask-scan-7x19.csv)（133 行，含每格所有有界段宽度 `cd_segments_nm` 与全部端点列）；
机器可读：[`MD-01-adopted-mask-scan-report.json`](MD-01-adopted-mask-scan-report.json)。

**不可用 12 点的如实说明（不把名义点或块总数外推成整片工艺窗）**：

- 8 个红格（CD 与端点都不过），精确坐标为：`(f=−150,d=0.60)`、`(−150,0.65)`、`(−100,0.60)`、`(−50,0.60)`、`(+50,0.60)`、`(+100,0.60)`、`(+150,0.60)`、`(+150,0.65)`。这些点 row 68 截面收缩到 620 nm（31 px，超出 [640,760] 容差），同时 7 行加固桥在低剂量+大离焦（σ 增至约 3.0–3.54 px）下传不过来，连对断开；
- 4 个琥珀格（CD 合格但端点不过）：`(−100,0.65)`、`(+100,0.65)`、`(−150,0.70)`、`(+150,0.70)`，CD=660 nm 仍在容差内，但桥连接在该组合下失效；
- 没有出现“仅端点过、CD 不过”的蓝格（端点合格的 121 格恰好 CD 也合格）。
- 对照：**未修正目标在同一扫描中没有任何一格同时满足两对端点**（隔离与连通对剂量的要求相反：低剂量缝易隔但桥断，高剂量桥连但缝粘），这正是必须做掩膜校正、且必须逐点核的原因。

“稍有偏差仍能用”的量化回答：名义相邻扫描核 9 点（Δf=±50 nm、Δd=±0.05）全部可用；放宽到 ±100 nm / 剂量 0.85–1.15 的 35 点全部可用；甚至 f=0 与 f=±50 三行在全部 19 档剂量（0.60–1.50）都可用。真正的边界只出现在扫描两端的低剂量角点。

## 7. 换目标图 / 换端点的复用方式（通用，不绑定本图）

求解器只依赖工作台同一套前向模型，端点几何从所选目标与坐标自动推导：

```bash
# 任意新目标 + 新端点（坐标仍为 x=列,y=行，左上 0）
python3 scripts/solve_endpoint_mask.py \
  --target /path/to/new-target.png \
  --connect 24,28,92,28 \
  --isolate 30,68,74,68 \
  --pitch 20 --sigma 2.5 --dose 1 --focus 0 --threshold 0.5 \
  --row 68 --required-cd 700 --cd-tol 60 \
  --outdir out-case --name adopted-mask
# 不给 --edit 时：自动生成“走廊加粗半径 × 缝隙加宽半径”校正族，
# 逐候选做名义核验 + 133 点扫描并按 policy（balanced/min-contour/max-window）排序，
# 族内无可行解时还会对走廊像素做 best-improvement 翻转搜索与冗余去除。
# 给出 --edit L,T,R,B,V（可重复，语义同矩形编辑器）时：该确定性矩形设计即采用掩膜，
# 同时仍跑完整家族排序作为证据；名义端点不过时脚本以退出码 2 失败。
```

也支持紧凑文本 `--endpoints-text "C 24,28-92,28; I 30,68-74,68"`（兼容 `C: x,y-x,y`、逗号四元组、括号写法）。
代码入口：`maskdose/synth.py`（`family_candidates / evaluate_candidate / auto_synthesize / greedy_polish / render_grid_png`）、
`maskdose/model.py: parse_endpoint_pairs/endpoint_relations/parse_endpoint_text`、
`maskdose/engine.py: focus_dose_window`。

工作台内的等价流程（已接入现有页面）：

1. **Open teaching originals**（或 Import 新目标图，role=target，填 pitch）；
2. 在右侧新字段 **“Endpoint pairs · x,y”** 填入如 `C 24,28-92,28; I 30,68-74,68`（已预填本次 MD-01 值作示例）；
3. 点 **“Generate corrected binary mask from target + endpoints”** → 后端 `POST /mask/api/synthesize` 用当前工艺参数跑通用搜索，把严格二值结果作为**新 mask 原始件**入库（provenance 记录目标 sha、端点、策略与评分），前端自动选中新掩膜并把比较源切回目标；
4. 选 **Target contour displacement** 核对缺失/多出；选 **Focus–exposure CD window**（row 用目标截面行）→ 表格在原 CD 列旁出现每对端点的逐点真伪与 `usable` 列，图层新增 `endpoint_pass_grid`、`usable_grid`；
5. 命名 **Save finding**；在 Saved findings 中 **Reopen finding** 即恢复目标、端点文本/结构、采用掩膜源、全部工艺与扫描设置并重算；**Reproduce original bytes** 校验摘要。

## 8. 保存、重开与下载（本次实际落库记录）

本地服务正在 `http://127.0.0.1:20773/` 运行（数据目录 `/workspace/runtime-data`，SQLite + blob；后台任务 ID `bqh4ef62w`）。
若环境重启，用以下命令可在同一数据上恢复全部记录：

```bash
cd /workspace && MASKDOSE_DATA=/workspace/runtime-data \
  MASKDOSE_HOST=127.0.0.1 PORT=20773 python3 -m maskdose.web
```

（`./start.sh` 的 Docker 路线使用命名卷 `maskdose-373_original-library`，与本本地数据目录相互独立；本次记录保存在上面的本地库中。）

库内记录（`GET /mask/api/state` 可见 5 个源、2 条 finding）：

| 记录 | ID | 内容 | 复算 |
|---|---|---|---|
| 采用掩膜源 | `b23001334d5e464586a6422bc3379fa3` | 导入的 `MD-01 · adopted endpoint-corrected binary mask …`，sha `9775af89…`，与交付 PNG 字节一致 | — |
| 目标源 | `05a614fc267f4534885d054ba53c6463` | MD-01 desired opening layout，sha `0c840585…` | — |
| Finding A（名义轮廓+端点） | `90739f1a90ee4605bc16c888960e4d42` | operation=contour，source=采用掩膜，comparison=目标，params 含完整 recipe/端点/adoption 规格 | `/reproduce` → **matches true**（digest `dd5d995c…`） |
| Finding B（7×19 扫描，主记录） | `9f29a1bd9efa48849b2fe07af7946d20` | operation=window，133 行 CD+端点表，report `usable_samples=121`；`params.adoption` 保留两张矩形编辑、选择理由、全部产物路径与 sha | `/reproduce` → **matches true**（digest `d56e1f92…`） |

下载方式：

- 工作区文件：直接取 [`/workspace/output/MD-01-adopted-mask.png`](MD-01-adopted-mask.png)（即“这张二值掩膜”）；
- HTTP 友好下载（PNG 文件名、image/png、字节 sha 与文件一致，已实测 200）：
  `http://127.0.0.1:20773/mask/api/source/b23001334d5e464586a6422bc3379fa3/mask-download`
- 工作台原字节下载：`/mask/api/source/b23001334d5e464586a6422bc3379fa3/original`；
- 保存扫描的 CSV：[`MD-01-saved-window-scan.csv`](MD-01-saved-window-scan.csv)（或 `/mask/api/finding/9f29a1bd…/csv`）；
- Evidence ZIP：[`MD-01-evidence-packet.zip`](MD-01-evidence-packet.zip)（Finding B，含 receipt、两个 originals 精确字节、measurements.csv、`CD_acceptance_grid.npy`/`endpoint_pass_grid.npy`/`usable_grid.npy`/support.npy）与
  [`MD-01-contour-evidence-packet.zip`](MD-01-contour-evidence-packet.zip)（Finding A）；ZIP 也可经 `/mask/api/exchange` 的 restore 动作在另一处重算恢复。

## 9. 交付文件清单（`/workspace/output/`）

| 文件 | 说明 |
|---|---|
| `MD-01-adopted-mask.png` | **实际采用的二值掩膜（可下载，128×96，{0,1}）** |
| `MD-01-target.png` | 选中的教学目标开口图精确字节（从库中下载） |
| `MD-01-adopted-mask-report.json` | 求解报告：参数、端点、完整候选家族排序与每候选扫描汇总 |
| `MD-01-adopted-mask-nominal-verification.json` | 名义重算端点检查 + 轮廓数值 |
| `MD-01-adopted-mask-scan-7x19.csv` | 133 点逐点 CD + 两对端点关系 + usable（主数据表） |
| `MD-01-adopted-mask-scan-report.json` | 133 行完整扫描 JSON |
| `MD-01-adopted-mask-contour-overlay.png` | 红多出/蓝缺失/绿一致叠加 |
| `MD-01-adopted-mask-missing.png` / `-extra.png` | 缺失 / 多出二值图 |
| `MD-01-adopted-mask-usable-grid.png` | 7×19 可用性格图 |
| `MD-01-adopted-mask-endpoint-map.png` | 端点连通/隔开核验图 |
| `MD-01-final-audit.txt` | 从交付文件独立重算并与 CSV 比对的审计输出（0 mismatch） |
| `MD-01-saved-window-scan.csv` | 经现有 save 链路导出的 finding CSV |
| `MD-01-evidence-packet.zip` / `MD-01-contour-evidence-packet.zip` | 现有 Evidence ZIP |

代码变更（工作区，未提交）：`maskdose/model.py`（端点解析/四邻域核验）、`maskdose/engine.py`（共享 7×19 端点扫描）、
`maskdose/synth.py`（新增通用合成器）、`maskdose/web.py`（`/mask/api/synthesize` 与掩膜下载路由）、
`scripts/solve_endpoint_mask.py`（新增通用 CLI）、`templates/maskdose.html` 与 `static/maskdose.js`（端点输入、生成按钮、重开回填、汇总列）。

## 10. 局限

本结果沿用 README 声明的教学 surrogate：高斯非相干 PSF + 可选扩散 + 标量阈值，无部分相干、三维胶、刻蚀与电学；
连接判定为栅格四邻域、像素级近似；CD“可用”仅指 row=68 的既有 700±60 nm 判据与两对端点在该格同时成立，
不构成整版工艺认证或向量 DRC。121/133 是**这张采用掩膜在规定扫描网格上的真实联合达标点数**；
网格外（更大剂量/离焦、不同 σ/阈值）不做推定。教学原件为程序化生成，不是物理量测。
