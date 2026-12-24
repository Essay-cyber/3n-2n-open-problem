F114 · v30　实数误差如何决定回推中的收敛分数
2026 年 12 月 21 日

主稿见根目录 PDF 和同名 Markdown。第 2 节处理 F113 的 337 个固定前缀，第 3–4 节处理多模数同步，第 5–7 节校正取整，第 8–13 节给出真实误差下的逐步退出构造，第 14 节单独处理预选清单。全部反例结论都是必要条件。原取整问题尚未解决。

复算 F114
在 research 目录下运行。使用 Python 3.10 以上标准库，C++17 编译器需支持 __int128 和 __builtin_clzll，如 64 位 Linux 的 GCC。整数筛使用约 150 MiB 内存。

python3 -B cert114.py
g++ -std=c++17 -O3 finite114.cpp -o finite114
./finite114
python3 -B audit114.py

第一步以有理数和向外舍入的界生成 bands114.txt。第二、三步在 44739275 ≤ M < 300000000 内按整数分组验证 190 段素数下界。缺少该步骤时，不能用单独的解析脚本声称低段已获证明。程序不使用浮点素数权重。audit114.py 是独立小例检查，仅用于核对代数和边界。对照输出见各同名 .log 文件，cert114.log 中的指数数值按 10^(-9) 计，k/M 及 factor 按有理数原值输出。

先前工作
reference 目录包含 F44–F48、F111、F112 和 F113 的存档。F113 的证明与 §15 复核要点配合阅读。旧稿里的相对路径按原压缩包结构书写，本包将旧研究程序放入 reference 的相应子目录。也可直接在 research 下运行下面两条命令。
python3 -B cert113.py
python3 -B audit113.py

本次重新执行过的 F44 项目在 reference/distance 下，用 Node.js 18 以上及 Python 3.10 以上运行。
python3 -B analytic44.py
python3 -B audit44.py
node window44.cjs 27
node finite44.cjs
node higher44.cjs

这些计算检查常数与有限覆盖，未代替对既有理论的独立评审。未重跑与本次推导无关的 F46 等全部存档脚本。本包没有把反例作为已知存在的对象，也没有把预置列表和可根据 Y 选择的子积混为一谈。

校验
解压后在包根目录执行 sha256sum -c SHA256SUMS.txt 可核对所有正文、程序与日志的字节。建议在首次复算前校验，避免平台换行符影响比较。
