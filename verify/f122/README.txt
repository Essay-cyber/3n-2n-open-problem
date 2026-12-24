华林取整问题 F122　v38　2026-12-23

先读 ATG_F122_v38.pdf。Distance_F44_F48_v38.pdf 的前 16 页是增订稿，后 21 页为原稿存档。两份 Markdown 均含公式源文，分页以 HTML 注释标记。未宣称证明了全部指标的取整恒等式。

复算
解压后在本目录运行以下命令。使用 Python 3.10 以上标准库及 Node.js 18 以上。常规复算不依赖联网或第三方库。请不要单独移动脚本，verify121.py 使用相对路径查找旧档。

python verify.py
python -B research/analytic122.py
python -B research/local122.py
python -B research/verify121.py
python -B research/sigma121.py
python -B research/structure121.py
node research/main121.js
node research/distance121.js

verify.py 用 SHA-256 核对 SHA256SUMS.txt 中列出的所有内容。其余各程序应与同名 .log 逐行相同。local122.py 的 toy n 输出是小指标、短区间演算，远未到第 8 节定理要求的长度。它们不检验真实失败，也不用于校准定理常数。

新增结果
analytic122.py 使用有理数、整数平方根和带余项的对数包围，复算 5 个公共商型、6 个平衡参数商型、纯 200 窗及 71 个分段。bonus.txt 每行前两列是权重分子与分母，中间两列是区间两端乘 10^7，末列为 u 乘 10^6。j = 2u，c = 1。
local122.py 用另一种多项式乘法复核积分比。它还检查行列式、边界跳变、α 为零的情况以及筛选常数。对无限区间的论证在主稿中。P、T、V 的候选总质量和实际匹配质量必须区分。

版本与依赖
reference 下保留两份用户工作区 v37 导出稿、旧版 Distance 原稿、本地存档 ATG_F121_v37.zip 和用于核验的 ATG_F120_v36.zip。两份 v37 稿使用的程序并不完全相同。导出版中的两段 JavaScript 分别提取为 main121.js 与 distance121.js，其中距离稿用 29 段加 15 项门槛。合订稿前 10 节采用另存的 45 段 Python 版，覆盖全部相邻整数。两组计算均已重跑。历史材料的原日期及结论仅代表相应版本。
F120 的两套素数幂筛、F119 的两次全区间核验没有在 F122 再跑。verify121.py 校验了旧档散列、筛记录和 F119 的 32 个区块。F119 归档嵌在 F120 中。要独立重复这些大计算，请按相应归档说明操作。
distance 目录是合订稿后附两部原稿的计算证书。进入该目录，按原稿第二部第 8 节运行七项程序。本轮已重跑并核对这七份日志。原稿的小指数扫描只到 134217827，不能代替 F119 扫描。
主稿中引用的 θ、ψ 显式界来自合订稿增订部分第 10 节的两篇文献。本轮使用已有文献结论，未重新证明这些外部估计。

