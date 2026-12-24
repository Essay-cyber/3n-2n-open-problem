华林取整问题　F117 v33　真实误差的整数判据与连续积分行的分母下界

ATG_F117_v33.pdf 为 16 页正文，ATG_F117_v33.md 为数学公式源稿。
定理 1 及其加强在第 2–4.1 节，定理 2 的陈述在第 8 节。结论的适用范围和未解决部分见第 14 节。

在本压缩包解压后的根目录，使用 Python 3.10 或更高版本运行以下三条命令。只用标准库。

python -B -S verify.py
python -B -S research/cert117.py
python -B -S research/audit117.py

首条命令逐项核对 SHA256SUMS.txt。后两条分别与 research/cert117.log、research/audit117.log 逐行对照。
cert117.py 使用 analytic44.py 中的有理区间运算。lower 表示下界，upper 表示上界，整数输出除以 10^9。M 的单调上界统一取 M0=44739275。
audit117.py 独立用多项式展开积分，另用小整数验证两个方向的推导与跨步消元恒等式。小例不代替正文证明。核验算术程序不等同于对全文的形式化验证。

reference/ATG_F116_v32.zip 是上一轮完整存档，内含 F115 与更早资料。验证 F116 的程序需要 Node.js 18 或更高版本。历史资料中的 F44 大范围扫描未重跑。
