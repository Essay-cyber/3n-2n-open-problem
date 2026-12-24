华林取整问题　F119 / v35　前驱候选的精确边界与高指数区间的选参

报告为 21 页 PDF 和同版 Markdown。原命题仍未证明。第 3–6 节讨论原初筛的轨道和边界，第 7–13 节使用重新选定的矩阵，第 14 节讨论奇数端点。

一　核验存档

在解压后的根目录运行下列命令。Python 3.10 或更高版本，前六项只用标准库。

python3 -B verify.py
python3 -B research/prime119.py
python3 -B research/grid119.py
python3 -B research/phase119.py
python3 -B research/end119.py
python3 -B research/audit119.py

首条命令核对 SHA256SUMS.txt，其余命令的标准输出对应 research 内同名 .log。prime119.py 使用三组窗口参数，第三组是第 13.1 节的等长选择。分母条件始终使用 0.18。第三组仅在短逼近及相应覆盖估计处改用 0.17。prime119 和 grid119 的比率按十亿倍定向取整，计数仍为整数原值。end119 中三个指数及余量栏按 10 的 15 次方放大，末列按十亿倍放大。phase119 的判别表只示范资格函数。

二　连续扫描

下列命令使用 64 位 Linux、GCC 和 GMP 开发库。第一条只做起止检查、日志衔接和 32,768 次叶内核对。第二条会重新计算 32 个区块，并与逐块结果精确比对。内存有限时将任务数设为 1。

python3 -B research/windows.py
python3 -B research/windows.py --scan --jobs 3

第一次分块扫描的记录在 research/window119.log。各列依次为首项、末项、根小数位、叶数、项数、命中数、最小边界距离、达到最小值的首个位置和状态。第二次全算的比对结果在 research/rescan119.log。两次采用同一整数程序，两次一致只能排查运行差异。误差证明在正文第 1 节。

三　沿用的材料

reference/ATG_F118_v34.zip 为原始归档，含 F117 及更早归档。旧项目依赖的外部素数分布定理沿用前稿。旧初筛的 G 取 F114 第 15 节所有满足商条件及非空条件的区间，包含解析下界为零的区间。新两档参数按 v35 第 9 节独立构造。

排版文件 typeset/f119.tex 可用 XeLaTeX 编译两次。需 Noto Serif CJK SC、Noto Sans CJK SC 与 Latin Modern Math。
