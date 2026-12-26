# Independent block certificate for the Waring floor problem

[中文推导与原始说明](README_zh.md) · [Stored block values](block_log.csv) · [Research index](../../overview/F105_F129_INDEX.md#independent-notes)

The direct upper-side check covers $2\le n\le 4095$. The 61 consecutive blocks start at $4096$ and end at $3{,}343{,}242{,}280$. The two-sided distance estimate $\|(3/2)^n\|>0.755^n$ applies only from $8003$ through that last endpoint. The larger example limit in the original Chinese instructions is outside this log.

## Check the log

Run from this directory with Python 3 and assertions enabled.

```sh
python3 check_log.py block_log.csv
```

This checks the inequalities and continuity and recomputes small slices for block starts up to 50,000. The [saved output](check_log_result.txt) is conditional on the large slices. To check those as well, use the full replay below.

## Reproduce all 61 blocks

Use a 64-bit platform with 64-bit `unsigned long`, a C compiler and GMP development files. Large exact powers require substantial memory. The low-memory program reads the slice one bit at a time. The [original program](block_verify.c) uses shifts to extract the same bits.

```sh
set -eu
work=$(mktemp -d)
gcc -O2 -Wall -Wextra block_verify_lowmem.c -lgmp -o "$work/check"
"$work/check" 3343242280 > "$work/log.csv" 2> "$work/prefix.txt"
diff -u block_status.txt "$work/prefix.txt"
cut -d, -f1-4 block_log.csv > "$work/expected"
cut -d, -f1-4 "$work/log.csv" > "$work/observed"
diff -u "$work/expected" "$work/observed"
python3 check_log.py "$work/log.csv"
```

The comparison uses the endpoints, the bound $H$ and the extracted 64 bits. Elapsed times depend on the machine and are excluded.

## 2026-12-26 复算记录

用 [低内存版](block_verify_lowmem.c) 重算原日志的全部 61 段。直接核验的前缀通过，区间起止点、$H$ 和 64 位切片逐行一致。计算止于原日志最后一行。上述复算与仓库根目录的自动检查分开执行。
