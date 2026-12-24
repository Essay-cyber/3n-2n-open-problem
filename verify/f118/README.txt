华林取整问题　F118 v34　反例前后的有理候选与连续失败长度

正文 PDF 共 17 页，Markdown 为同版数学公式源稿。第 4–7 节处理初筛与辅助矩阵，第 8–12 节处理位移与连续失败跨度，第 13–15 节给出多组参数共同的异常方向限制。第 16 节列明尚未证明的内容。

使用 Python 3.10+ 与 Node.js 18+，不需要第三方包。在解压根目录执行

python -B -S verify.py
python -B -S research/cert118.py
python -B -S research/audit118.py
node research/window118.cjs

verify.py 对照 SHA256SUMS.txt 核对文件。其他三项的标准输出分别与 research 中同名 .log 对照。窗口程序会进行大整数乘方及分段递推，耗时较长。
cert118.py 的十组参数按起点排列。span、2、high 分别表示连续失败跨度、0.75 和 0.68 底数。数值界用十的负十五次方为单位，H、计数和末行的区间长度按整数原值输出。计算过程只用整数和有理数。
audit118.py 的小例独立核对代数步骤及窗口舍入，不代替无限区间证明。window118.cjs 覆盖含两端的 134217828 至 201326691。更早的连续范围沿用 F44，本包未重新执行该旧扫描。
reference/ATG_F117_v33.zip 是上轮完整存档，逐级保留较早稿和证书。原取整问题仍未证明。
