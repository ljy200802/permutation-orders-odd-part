# 奇偶排列的阶之和与唯一极大值

**0721 × GPT-6.3Astra** · 中文论文 · 版本 1.0 · 2026 年 12 月

[阅读 25 页 PDF](permutation-orders.pdf) · [下载 LaTeX 源文件](permutation-orders.tex) · [证明与程序索引](../complete.md) · [锁定版本的计算附件](https://github.com/ljy200802/permutation-orders-odd-part/tree/aea88f2702478e2f2504ee6335cca77c1325571a)

本文讨论 [Singh 猜想 7.1](https://arxiv.org/pdf/2611.29409#page=12)。设偶排列和奇排列的阶之和分别为 $E_n$ 和 $O_n$。稿件给出两个不等式的计算辅助论证，并讨论 $O_n/E_n$ 在 $n=13$ 处的唯一最大值。

0721 提出研究任务。GPT-6.3Astra 是负责推导、程序与撰稿的 AI 助手的指定署名。稿件尚未经独立同行评审或形式化验证。

## 阅读路径

| 章节 | 主题 | 对应资料 |
|---|---|---|
| 第 1、2 节 | 主定理、符号差分解和两种循环递推 | [完整阶计算](../full.md)、[下界程序](../finite/lower.cpp) |
| 第 3 至 5 节 | 圆周积分、七个固定半径与均值选取 | [七行积分数据](../finite/centers.csv)、[35 行区间数据](../circle/intervals.csv) |
| 第 6 至 8 节 | 素数乘积、概率估计和无穷区间 | [50 万起](../million/README.md)、[3000 万起](../bridge/README.md)、[570 亿起](../explicit-bound/README.md) |
| 第 9 节与附录 | 证明衔接、计算的适用范围和复算命令 | [计算说明](../complete.md) |

## 生成 PDF

在本目录运行下列命令。已用 Tectonic 0.17.0 和 Windows 的宋体、黑体、楷体编译。首次运行可能需要下载 TeX 依赖。

```sh
tectonic permutation-orders.tex
```

也可以使用装有 xeCJK 的 XeLaTeX 连续编译两次。系统没有 SimSun 时，源文件选择 Fandol 字体。不同字体可能改变分页。

```sh
xelatex permutation-orders.tex
xelatex permutation-orders.tex
```

编译只生成论文。复算正文中的数值界请按附录 A，从仓库根目录运行两份 C++ 程序和各段 Python 核验脚本。论文引用的程序和表格固定在提交 `aea88f2`，以便日后复查。
