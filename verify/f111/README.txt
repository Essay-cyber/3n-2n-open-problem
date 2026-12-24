华林取整问题  v27  2026-12-21

建议先读 ATG_F111_v27.pdf 第 1、7、11、15、18 页，再审查常数和复算过程。
两份正文均有同名 Markdown，未经同行评议，未对外提交。
ATG_F111_v27 第 6、10 节证明跨参数唯一性。第 13、14 节使用不同模数。
第 17 节关于前置指标的限制以 n 是最小反例为条件。
Distance_F44_F48_v27 为修订的独立预印本。第 12 节补充了公因子含 3 的情况。

解压后，使用 Python 3.10 或更新版本，Node.js 18 或更新版本。
所有数学脚本均只需标准库。程序与数据分组放置，运行前请进入对应目录。

research
    python certify.py
    python audit111.py
    python replay.py

第一项验证解析常数。第二项使用整数和有理数交叉检查。
第三项在临时目录用 prior 中的前稿代码复算七项并核对输出，含 63 组原始移位积分，耗时较长。
前稿单独的 shifts.py、dual.py 位于 research/prior。
reference 中附 F105–F110 及 F72–F76 的 Markdown 原文，便于逐行核对。

distance
    python analytic44.py
    node finite44.cjs
    node higher44.cjs
    node window44.cjs 27
    python audit44.py
    python check46.py
    python audit46.py

窗口核验固定参数 27，访问区间为 100 到 134217827。日志见各程序同名 .log 文件。
两份研究稿对 120 亿使用的是部分估计的有效起点，未将逐项验证至 120 亿作为前提。
包内 SHA256SUMS.txt 给出其余各文件的摘要。
