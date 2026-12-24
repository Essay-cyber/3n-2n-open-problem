华林取整问题　F120 / v36　连续失败的五分之一界与轨道的联合分母

ATG_F120_v36.pdf 与同名 Markdown 含完整论证。原命题尚未证明。
第 1–6 节涉及全指标的跨度与双侧距离。第 7–14 节涉及原网格及联合分母。
第 15 节给出等价检验。第 16–18 节涉及模核和跨矩阵限制。

一　解压后从根目录运行

Python 3.10 或更高版本，只依赖标准库。先验文件，再重建区间。

python3 -B verify.py
python3 -B research/span120.py
python3 -B research/orbit120.py
python3 -B research/endpoint120.py
python3 -B research/cross120.py
python3 -B research/audit120.py
python3 -B verify.py

脚本的标准输出对应 research 下同名 .log。span120.py 将重写 research/bands120.txt。
两次 verify.py 都应通过。span120.py 只做解析参数准备，需配合下一节的整数筛。
math120.py 给出有理数算术。参数和余量多数用十亿倍整数，见各行标记及脚本。
orbit120.py 的 joint divisor 是整个与 6 互素部分的整除上界，不是实测分母。
cross120.py 的 span=0 指前两行。scale=97/100 是对照，正文取 241/250。

二　素数幂筛

使用支持 __int128 的 64 位 Linux、GCC 和 C++17，建议保留 2 GB 空闲内存。
两版请顺序执行。所需时间取决于机器。主算和复算均已完成，结果见两个日志。
两次运行采用同一算法，第二次改变前缀步长、分块初值与步长调整阈值。

g++ -std=c++17 -O3 -ftrapv research/sieve120.cpp -o sieve120
./sieve120 research/bands120.txt > main.log
diff -u research/sieve120.log main.log
g++ -std=c++17 -O3 -ftrapv research/sieve_alt.cpp -o sieve_alt
./sieve_alt research/bands120.txt > alt.log
diff -u research/sieve_alt.log alt.log

bands120.txt 有两组，顺序为跨度、双侧。每组首行列出最小 W、放大 2^48 的目标、区间数。
其后四列为 l、u、1.88 sqrt(u)、4e-8 u，放大 2^48 后分别向上、向下、向上、向上取整。
日志的 minimum slack x1e12 是每一有限块总权重下界超出已取整目标的量，除以块右端再乘 10^12 向下取整。
纯解析半轴的余量另以 2^48 为单位记录。两组都完成时末行应为 SIEVE PASS 2。

三　前稿与排版

reference/ATG_F119_v35.zip 是原始前稿，包含此前归档。其扫描上界为 2,147,483,747。
本版未重新运行该扫描。audit120.py 已核对前稿文件散列、扫描区块及最小值，也做独立小例检验。
重算前稿全范围请按该包 README.txt 的 --scan 步骤执行。前稿边界核算在其 research/phase119.py。
本版素数区间证明使用的外部解析估计与链接见第 6 节。

typeset/f120.tex 用 XeLaTeX 编译两次生成书签。字体需 Noto Serif CJK SC、Noto Sans CJK SC、Latin Modern Math。
