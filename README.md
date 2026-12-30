# miniCDR

**用最少的代码，预测最可能的结果。**

miniCDR 将一个抗体 IMGT CDR 边界预测神经网络压缩为单个 49,337 字节的 Python 文件（`rules/antibody_cdr.py`）：权重以 8-bit ASCII 字符内联在一条 NumPy 表达式中，推理只需 Python + NumPy，不依赖 PyTorch、ESM-2 或任何外部模型文件。

本项目受 **Yibo-Wen 的 [life.zip](https://github.com/Open-SSI/life.zip)** 启发：将学习到的生物序列规律固化为可独立运行、可审计、零外部依赖的极简程序，而非在每次推理时加载大型专用模型。

## 功能

- 输入：抗体**重链可变区（VH）**氨基酸序列（大写 ASCII，`A–Z`，未知残基用 `X`）
- 输出：与输入等长的逐残基类别数组（`0`=FR、`1`=CDR1、`2`=CDR2、`3`=CDR3），以及三段 CDR 的序列、起止位置与长度
- 编号体系：**IMGT**（CDR-IMGT）
- 尺寸与依赖：47,844 个量化权重标量，单文件 49,337 字节；仅需 Python 3 + NumPy

## 用法

直接运行示例：

```bash
python run_demo.py
```

输出（曲妥珠单抗 VH）：

```text
  CDR1: GFNIKDTY       (pos 26-33, len 8)
  CDR2: IYPTNGYT       (pos 51-58, len 8)
  CDR3: SRWGGDGFYAMDY  (pos 97-109, len 13)
```

预测自己的序列：

```python
from pathlib import Path
import numpy as np

expr = Path("rules/antibody_cdr.py").read_text(encoding="utf-8")
seq = "EVQLVESGGGLVQPGGSLRLSCAASGFNIKDTYIHWVRQAPGKGLEWVARIYPTNGYTRYA" \
      "DSVKGRFTISADTSKNTAYLQMNSLRAEDTAVYYCSRWGGDGFYAMDYWGQGTLVTVSS"
x = np.frombuffer(seq.encode("ascii"), dtype=np.uint8)
y = eval(expr, {"np": np, "x": x})   # 逐残基类别 0/1/2/3
print("".join(".123"[int(v)] for v in y))
```

> `eval` 仅用于可信来源文件；`rules/antibody_cdr.py` 是模型权重本身，不是普通脚本，需由外部提供 `np` 与 `x` 后求值。

## 比较结果

### 1. 留出测试集（SAbDab2，IMGT 注释，按 PDB 分组 80/20；880 条链、107,982 个残基）

| 方法 | 4 类准确率 | macro-F1 | FR / CDR1 / CDR2 / CDR3 F1 |
|---|---:|---:|---|
| IMGT 保守锚点偏移基线（无学习） | 0.825721 | 0.689239 | 0.8829 / 0.7331 / 0.3393 / 0.8016 |
| PyTorch 小网络（浮点） | 0.999593 | 0.999334 | 0.9997 / 0.9994 / 0.9991 / 0.9990 |
| **量化单文件（本仓库）** | **0.999602** | **0.999344** | 0.9998 / 0.9994 / 0.9991 / 0.9991 |

量化与浮点模型逐残基一致 **107,981 / 107,982**（99.999%），整链完全一致 **879 / 880**。

### 2. 临床常见单抗（7 个，均不在训练/测试集中）

| 抗体 | PDB | 长度 | 4 类准确率 | CDR-F1 | CDR 三段全中 |
|---|---|---:|---:|---:|---|
| 曲妥珠单抗（赫赛汀） | 1N8Z | 120 | 1.0000 | 1.0000 | 3/3 |
| 贝伐珠单抗（安维汀） | 1BJ1 | 123 | 1.0000 | 1.0000 | 3/3 |
| 利妥昔单抗（美罗华） | 6VJA | 121 | 1.0000 | 1.0000 | 3/3 |
| 阿达木单抗（修美乐） | 4NYL | 121 | 1.0000 | 1.0000 | 3/3 |
| 西妥昔单抗（爱必妥） | 1YY9 | 119 | 1.0000 | 1.0000 | 3/3 |
| 帕博利珠单抗（K 药） | 5JXE | 120 | 0.9667 | 0.9286 | 1/3 |
| 纳武利尤单抗（O 药） | 5GGQ | 113 | 0.9823 | 0.9545 | 2/3 |

合计 837 个残基，逐残基准确率 **0.992832**，CDR 边界全中 **18 / 21**（85.7%）。3 处偏差均为边界 sliding：K 药 CDR1 多 2 残基、CDR2 少 3 残基；O 药 CDR3 多 4 残基（侵入 FR4 的 `WGQG`）。

## 范围与局限

- 仅覆盖**重链 VH** 与 **IMGT 编号**；轻链与其他编号方案（Chothia / Aho / North）未覆盖。
- 训练标签来自 SAbDab2 结构抗体；对非典型序列、极短 CDR3 与 FR4 保守基序附近可能出现 2–4 个残基的边界偏移，正式注释建议结合保守锚点或 ANARCI 等工具复核。
- 推理为 1D 序列二分类/四分类，不预测 CDR 三维构象或亲和力。

## 致谢

模型压缩与"代码即模型"的打包思路受 Yibo-Wen 的 [life.zip](https://github.com/Open-SSI/life.zip) 启发；训练与评测标注来自 [SAbDab2](https://opig.stats.ox.ac.uk/webapps/sabdab-sabpred/sabdab/)。
