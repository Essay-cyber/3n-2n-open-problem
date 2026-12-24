华林取整问题  |  F112　v28　2026-12-21

先看 ATG_F112_v28.pdf 第 1 页。原问题尚未证明。
第 6 节和第 19 节给出固定矩阵的异常步长判据。
第 10–13 节和第 18 节讨论连分数的分母及原模数。
第 14 节、第 19 节的人工例子只检验逻辑。

reference 内为两份未改动的前稿和距离下界的原复算材料。
research 内含本稿和 F111 的标准库复算脚本、依赖及预期日志。
请将整个压缩包解压。在 research 目录中用 Python 3.10 或更高版本逐行执行

python -B -S certify.py
python -B -S audit111.py
python -B -S cert112.py
python -B -S audit112.py
python -B -S window112.py
python -B -S dual112.py

与同名 .log 逐行对照。无需联网或安装第三方库。
这里的六项不包括重新运行 F44 的大范围扫描。扫描输出随前稿放在 reference/distance 目录。
SHA256SUMS.txt 含除自身以外所有文件的 SHA-256 值。
