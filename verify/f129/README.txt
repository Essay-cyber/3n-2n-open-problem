华林取整问题　F129 / v45　完整零点与两行积分法的定量边界
2026-12-23

建议先读 ATG_F129_v45.pdf 的第 1、13、20 页。ATG_F129_v45.md 为公式源文，
ATG_F129_v45.html 可在支持 MathML 的浏览器中离线阅读。

本稿没有证明原取整猜想。实际距离下界的底数与指定方法不能达到的底数是两类结论。
定理 2 专门针对两行共用的约分因子与按项绝对值上界。任何依赖实际 Y 的约分均不在其范围内。

一　快速复算

完整解压后，在本文件所在目录使用 Python 3.11 或更高版本运行。仅需标准库。
请保持断言开启。bands129.py 会重新生成两个 txt 文件，结果应与随附输入逐字相同。

python -B verify.py
python -B research/identity129.py
python -B research/bands129.py
python -B research/audit129.py
python -B research/barrier129.py --replay
python -B verify.py

identity129.py 核验重数边界、积分整式、行列式、单进位同余、双进位和 F119 日志。
bands129.py 用有理数复算全部积分峰值、余量、区间文件与纯解析起点。
audit129.py 核对主算和改分块日志的区间连续性、尾部估计。此步不重新执行素数筛。
barrier129.py --replay 对 tree129.txt 的所有末级三角形重新判号。
运行 python -B research/barrier129.py 会从头生成细分树，所需时间较长。
本轮已做完整生成和末级复验。第 12–17 节不依赖 F119 的扫描或 C++ 的有限筛。

二　重做第 10 节的分块覆盖

本版实际使用 64 位 MSVC 编译，也提供支持 __uint128_t 的 64 位 GCC 路径。
建议保留 1 GB 以上空闲内存。先做第一节复算，再按顺序运行。程序使用 4 个线程。

在 Windows x64 开发者命令提示符中运行

cl /nologo /std:c++17 /O2 /EHsc research\sieve129.cpp /Fe:sieve129.exe
sieve129.exe research\bands129.txt
sieve129.exe research\span129.txt
sieve129.exe research\bands129.txt 196613
sieve129.exe research\span129.txt 196613

在 Linux / GCC 上可采用以下命令

g++ -std=c++17 -O3 -pthread research/sieve129.cpp -o sieve129
./sieve129 research/bands129.txt
./sieve129 research/span129.txt
./sieve129 research/bands129.txt 196613
./sieve129 research/span129.txt 196613

四次输出依次对应 research 下的 sieve129.log、span129.log、bands129_alt.log、span129_alt.log。
参数 196613 只改变初始分割。两次不同分块仍是同一实现。最后一行都应为 PASS 及块数。
bands129.txt 和 span129.txt 的第一行依次为 W0、目标乘 2^48 向上取整值、区间数、解析起点。
其余各行是正文第 9 节的四个整数。权重总和以 2^20 为单位，区间端点以 2^48 为单位。
所有比较只用整数。上端查询最多 2^32，分段筛每次处理 2^19 个连续整数。
小于等于 2^25 的索引按 2 对齐，更大的按 64 对齐，下端向上、上端向下。
有限计算中 W 小于 2^44，解析净宽度和目标均小于 1/4。乘后移位前保留乘积的 128 位。
不同段的素数幂区间不重叠。单项权重不超过 32 ln(2) 乘 2^20，权重总和小于 2^57。
向下权重的整数乘法取高低两半实现，不依赖浮点舍入行为。

三　旧稿依赖

reference/ATG_F128_v44.zip 为原始归档。reference/ATG_F119_v35.md、window119.c 和
window119.log 是旧版的正文、原扫描程序和日志。本次已核验日志，未重新扫描全范围。
第 7 节第一行在 n≥2147483748 的结论独立于该旧扫描。第 7 节后三行还可省去 C++ 分段筛。

若需单独复做第 11 节的旧扫描，请在 64 位 Linux 上安装 GMP 开发库，在本包目录执行

gcc -std=c11 -O3 reference/window119.c -lgmp -o window119
for i in $(seq 0 31); do ./window119 $((100+i*67108864)) 22 || break; done

按每行的 9 列与 reference/window119.log 比较。旧程序要求 unsigned long 为 64 位。
本包不含可执行文件，源码、日志和正文由 SHA256SUMS.txt 核验。
