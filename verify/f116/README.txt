华林取整问题　F116 v32　复算包

正文为此前 F116 研究页的分页整理版。附录代码与运行日志单列在 research 中。
在解压目录运行下列两条命令。

python -B -S verify.py
node research/cert116.cjs

使用 Python 3.10+ 和 Node.js 18+，均无需额外依赖。将第二条命令的标准输出与 research/cert116.log 逐行比较。证书核验删去素数的损失、阶数界、配对与覆盖常数、分母估计和小例。旧版完整存档在 reference/ATG_F115_v31.zip，内含 F114 与更早结果。F44 的大范围扫描沿用前稿。本文不声称完成原题证明。
