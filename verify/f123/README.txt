华林取整问题　F123　v39　2026-12-23

阅读
ATG_F123_v39.pdf 为研究续稿。先看首页、第 8.1、8.3、11–13 节。第 8.3 节仅针对大匹配。小匹配时，分母增长界不能单独排除失败。
Distance_F44_F48_v39.pdf 为独立排版的 16 页距离预印本。旧稿附录、旧参数表和历史计算的复核材料保留在 reference/ATG_F122_v38.zip。两份 Markdown 是可编辑的公式源稿，HTML 注释标记分页。typeset 内附相应的 XeLaTeX 源文件，编译需 Noto Serif CJK SC、Noto Sans CJK SC 和 Latin Modern Math。正文中出现的字母在两篇稿件中可能有不同定义。
本次未对外投稿，未证明华林取整恒等式。全部研究结论均待独立检查。

复算
解压后进入主目录，使用 Python 3.10 或更高版本，无需第三方库或网络。建议先核对收到的程序再运行。

python -B verify.py
python -B research/proof123.py
python -B research/experiments123.py

第一条核对所有清单文件。第二条复算有理数界、连分数周期、分母范围及重合计数。第三条用小整数矩阵、非整数测试点与真实上取整序列核对恒等式和计数。程序输出分别与 research 下对应的 .log 对照。research/math120.py 是沿用的有理数舍入模块。

距离预印本的计算补充
在主目录下运行以下命令，或按距离稿第 10 节操作。

python -m zipfile -e reference/ATG_F122_v38.zip prev
cd prev
python -B verify.py
python -B research/verify121.py
python -B research/analytic122.py
python -B research/local122.py

本轮核对了旧包清单和上述三个旧程序的归档输出。未重跑历史上的 F119 长区间扫描及 F120 大规模素数幂筛。核对日志不等于对底层计算的独立复现。若要全量复现，应继续按照 prev/reference/ATG_F120_v36.zip 及其内部的 F119 归档说明操作。旧包保留原貌和日期，旧版研究简报不替代本版证明。
