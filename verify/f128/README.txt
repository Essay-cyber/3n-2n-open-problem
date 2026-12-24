华林取整问题　F128 / v44　相邻截断与部分商的区分能力
2026-12-23

建议先读 ATG_F128_v44.pdf 的第 1、18–20 页。ATG_F128_v44.md 为源文。
ATG_F128_v44.html 为离线公式版，建议用支持 MathML 的现代浏览器打开。
reference/ATG_F127_v43.zip 保留上一次研究包，便于定位沿用的素数估计与模型条件。

本稿没有证明原猜想。第 2 节只给出等价转移。第 10 节对满足局部整性的候选取平均。
第 13 节是改变分子的模型定理。第 17 节精确计算保留低位、重零点和加权矩时的改动步长。
第 18 节第二道门槛迫使分子不变，不能排除原分子自身的小误差。

完整解压后，在本文件所在目录执行。建议 Python 3.11 或更高版本，只需标准库，请保持断言开启。

python -B verify.py
python -B research/proof128.py
python -B research/local128.py
python -B research/pairs128.py
python -B research/five128.py
python -B research/block128.py
python -B research/stride128.py

verify.py 读入 SHA256SUMS.txt 并核验包内各文件。
proof128.py 调用 math120.py 的有理对数上下界。浮点输出仅供阅读。
local128.py 检查真实端点、相邻指数、人工小误差连分数及单点递推偏差。
pairs128.py 分别报告全枚举和固定种子的分层抽样。抽样只做有限数值对照。
five128.py 在三个有限指标下验证五阶差分。步长在定理允许的量级内，未加旧稿的素数筛。
block128.py 检查线性多个加权矩、正整数系数及选定误差。
stride128.py 从有理函数展开和二、三进赋值两条路径计算最小步长，并按该步长重建多项式。
同名 .log 为本版实际运行记录。有限程序不替代正文中对渐近极限的证明。
