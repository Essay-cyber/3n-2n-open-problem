华林取整问题　2026-12-21

ATG_F105_F110.pdf 和同名 Markdown
第 2–4 节为三条无限序列的单阶约分与直接计算。
第 8–13 节为两个二次式格和连续三行的正权组合。
第 14–17 节为固定方向下的对偶判据。
第 18–22 节为放宽格的正定最小值定理及复算。
第 23 节列出完整复算命令。

Distance_F44_F48.pdf 和同名 Markdown
独立预印本，含无权距离下界和赋值加权版本。未经同行评议。
reference 目录附 F99–F104，供追溯所用积分和估计。
两份稿件均未完成原取整猜想。小样本计算与全指标定理的范围见各自正文。

复算建议

解压到可写目录。使用 Python 3.10 或更新版本与 Node.js 18 或更新版本。只用标准库。
部分脚本会在当前目录重建同名数据文件，可在副本中运行。各目录附原运行记录和所需输入。

进入 research 目录。单独运行下列第一条即可用贝塔积分核验 B 组五例，不调用搜索程序。

python witness.py
python verifymix.py
python checkmin.py
python adjacent.py
python dual.py
python lift2.py
python bounds.py

进入 distance 目录。窗口测试固定使用参数 27，完整访问 134217728 个指标。

python analytic44.py
node finite44.cjs
node higher44.cjs
node window44.cjs 27
python audit44.py
python check46.py
python audit46.py

包内 SHA256SUMS.txt 给出其余所有成员的摘要。
