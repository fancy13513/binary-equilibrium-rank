# 五维预测为何需要六个微观状态

**A binary equilibrium process of predictive rank five that requires six Markov states**

[中文论文 PDF](paper-zh.pdf) · [English PDF](manuscript.pdf) · [中文网页稿](paper-zh.md) · [证明复核与文献说明](REVIEW.md) · [复现脚本](reproduce.py)

第二版，2026 年 12 月 29 日。AI 辅助理论研究稿，未经独立同行评议。所用数据均由文中的有理数矩阵生成。

仪器只能读到 A 或 B，背后最少需要多少个微观状态？我们给出一条六态详细平衡链。五维线性表示能精确计算它的全部观测概率，但任何五态连续时间链都会在某些概率上出错。即使允许单向跃迁，结论也不变。

![六态网络及其相对五态星形模型的三时刻概率差](network.svg)

左图的每条边均可双向跃迁。右图比较相邻时间差相同的三次 A 概率，纵轴放大一千倍。五态星形对照重现了每个时间差的两时刻分布。图中的差值只涉及这个对照，排除全部候选的证明见中文稿第 4–5 节或英文稿第 3 节。

## 结论的边界

默认模型为有限、稳态、齐次马尔可夫链，读数由当前状态确定。目标不可约并满足详细平衡，竞争者不要求可逆或不可约。时间单位由 [速率表](rates.csv) 固定。

| 需要匹配的对象 | 候选模型 | 本例最小状态数 |
|---|---|---|
| 所有正间隔、任意长度的记录 | 连续时间 | 6 |
| 所有两时刻联合分布 | 连续时间 | 5 |
| 任一固定正间隔下的 17 项总体概率 | 由同间隔采样得到的连续时间链 | 6 |
| 独立单位指数间隔取平均后的同一组概率 | 同采样规则下的连续时间链 | 6 |
| 固定间隔至少为 2 的完整网格记录 | 任意离散时间转移矩阵 | 5 |
| 充分小的正间隔下的完整网格记录 | 任意离散时间转移矩阵 | 6 |

17 项包括 8 项单次或两次 A 概率和 9 项有序三次 A 概率。它们给出总体层面的严格分离。没有给出最小样本量、统一容错率、离散采样临界间隔或 17 项的最优性。目标本身是平衡过程，低阶拟合失败不能证明存在耗散。

## 离线复现

在解压目录中运行以下命令。使用 Python 3.10 或以上版本的标准库，无需网络、随机种子或第三方数值包。

~~~sh
python -B reproduce.py
~~~

脚本先核对 [SHA256SUMS](SHA256SUMS) 记录的其余 16 个文件，再运行下表各项，并与随附数据和 SVG 比较。预期末行为 `PASS. Both rational tables, 401 comparison rows and the SVG agree.`。若 Git 自动把文本换成 CRLF，脚本会报告并在统一到 LF 后复核。散列用于检查文件一致性，不认证作者身份。

| 可单独运行的命令 | 检查内容 |
|---|---|
| `python -B verify.py` | 从辅助星形链构造目标，验证详细平衡、秩、采样恢复和长度 1 至 8 的全部 510 个二值词 |
| `python -B audit_certificate.py` | 从印刷的生成元独立重算，核对余子式、几何不等式、采样和可压缩负对照 |
| `python -B compare.py` | 构造匹配两时刻分布的五态星形链，检查 401 个网格点 |

所有命令默认只打印结果。用 `verify.py --rates` 和 `verify.py --csv` 输出两份精确表，用 `compare.py --csv` 和 `compare.py --svg` 输出数值表和图。选项都通过 Python 运行。打印的关键量包括行列式 `299777777/320000`、有限收缩上界 `-31/200`、极限上界 `-31/100`。后两个数仅属于锥坐标。无限多个候选模型由论文的解析证明排除。

## 数据与源码

- [rates.csv](rates.csv) 每行含状态号、标签、稳态质量及生成元的一整行。速率单位为时间单位的倒数，对角元为负离开率。
- [moments.csv](moments.csv) 使用相互独立且与系统独立的单位速率指数间隔，保留重复读数。C 的 i 表示间隔数，0 表示单次概率。T 的 i 和 j 是两段连续间隔数。`exact` 为分数，`decimal` 为近似值。
- [curves.csv](curves.csv) 在固定间隔 t 从 0 到 4、步长 0.01 时给出两模型的两次和三次 A 概率。数字 6、5 表示状态数。`excess` 等于 T6 减 T5。图只画到 t=2。浮点表采用绝对误差 2×10⁻¹³ 校验。
- [英文 TeX](manuscript.tex) 和 [中文 TeX](paper-zh.tex) 均独立可编译。中英文按各自章节编号。中文 Markdown 另含示意图。编译可用 Tectonic 0.17.0，首次运行可能下载宏包和 Fandol 字体。请在单独的构建目录执行，保留发行版 PDF 以便校验。编译时间等元数据会改变 PDF 哈希。

~~~sh
tectonic --untrusted --outdir . ../manuscript.tex
tectonic --untrusted --outdir . ../paper-zh.tex
~~~

以上两行假设当前目录为项目根目录下新建的空子目录。核验数据无需编译论文。

## English overview

For the six-state stationary reversible CTMC in [rates.csv](rates.csv), the binary prediction dimensions are (3, 2). A simultaneous similarity argument and two invariant cones exclude every five-state CTMC with deterministic labels, including irreversible competitors. A five-state equilibrium star still matches all two-time laws. At each fixed positive spacing, 17 population probabilities involving up to three readings separate the target from all CTMCs of order at most five. The same holds for independent rate-one exponential gaps averaged over time. For spacings at least two, a five-state reversible discrete chain matches every sampled word if no continuous-time embedding is required.

Read [the paper](manuscript.pdf) and run `python -B reproduce.py` from this directory on Python 3.10+. The code checks finite identities and numerical examples. The proof is analytic. This AI-assisted draft addresses the question in [Petkov, Hexagon 2611.00658v1, Appendix M](https://hexagonmath.org/pdf/2611.00658v1#page=38). No claim of priority, peer review or experimental validation is made.

[License](LICENSE) — MIT for Python code, CC BY 4.0 for original manuscripts, documentation, figure and data to the extent licensed.
