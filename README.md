# BLAST 结果序列分类整理工具

将 BLAST 输出的 FASTA 格式结果文件，按物种自动分类并保存为独立的序列文件。

---

## 目录结构

```
工作目录/
├── config.json                  ← 配置文件（可修改参数）
├── process_blast.py             ← 主程序
├── Mycoplasmoides pneumoniae_16s_blast.txt  ← 输入文件（BLAST 结果，FASTA 格式）
├── README.md                    ← 本说明文档
└── classified_seqs/             ← 输出目录（由程序自动生成，与输入文件同路径）
    ├── Mycoplasmoides_genitalium/
    │   ├── CP145105.1_Mycoplasmoides_genitalium.fasta
    │   └── ...
    ├── Mycoplasma_gallisepticum/
    │   └── ...
    └── Uncultured_bacterium/
        └── ...
```

---

## 运行方式

### 基本运行

```bash
# 在文件所在目录下执行
python process_blast.py
```

### 运行结果示例

```
配置文件: D:\...\config.json
输入文件: D:\...\Mycoplasmoides pneumoniae_16s_blast.txt
输出目录: D:\...\classified_seqs
长度上限: 5000 bp
过滤关键词: ['synthetic', ' partial']

共读取到 1066 条序列
关键词过滤: 移除 886 条, 保留 180 条
长度过滤 (≤5000bp): 保留 180 条, 实际范围 509–1489 bp
Accession 去重: 114 条 (去掉了 66 条重复)

共识别到 21 个物种分类：
  [ 26条] Mycoplasmoides_gallisepticum
  [ 22条] Mycoplasmoides_genitalium
  [ 14条] Mycoplasma_gallisepticum
  ...

完成！共保存 114 条序列到 21 个物种文件夹
输出目录: D:\...\classified_seqs
```

---

## 处理流程

### 流程图

```
输入文件 (FASTA)
     │
     ▼
┌─────────────────────┐
│ 第1步：关键词过滤    │  ← 剔除标题含 Synthetic / partial 的序列
└─────────┬───────────┘
          ▼
┌─────────────────────┐
│ 第2步：长度过滤      │  ← 剔除超过 max_seq_length 的序列
└─────────┬───────────┘
          ▼
┌─────────────────────┐
│ 第3步：Accession 去重 │  ← 登录号相同的只保留第一条
└─────────┬───────────┘
          ▼
┌─────────────────────┐
│ 第4步：物种分类输出   │  ← 按属+种建文件夹，每条存为独立文件
└─────────────────────┘
     │
     ▼
输出目录 (classified_seqs/)
```

### 各步骤说明

#### 第1步 — 关键词过滤

**目的：** 剔除不想要的序列（如人工合成序列、部分序列）。

扫描每条序列的 FASTA 标题行（`>` 开头那一行），如果包含配置文件中 `filter_keywords` 中的任意关键词（**不区分大小写**），则该序列被剔除。

> 注意：关键词 ` partial` 前面带空格，是为了避免误杀标题中含有 "partial" 其他含义的罕见情况。

#### 第2步 — 长度过滤

**目的：** 剔除过长或过短的序列。

计算每条序列的碱基数，只保留长度 **≤ max_seq_length** 的序列。

> 16S rRNA 全长通常约 1500 bp，设 5000 bp 作为上限已足够宽松，可以排除混入的基因组大片段。

#### 第3步 — Accession 去重

**目的：** 同一个登录号（如 `CP145105.1`）只保留第一次出现的那条序列。

BLAST 结果中同一个序列可能因匹配多个区间而重复出现，去重后避免冗余。

#### 第4步 — 物种分类输出

**目的：** 按物种名自动建立文件夹，每条序列单独保存为一个 FASTA 文件。

**物种名提取规则（由 `get_two_field_species()` 实现）：**

1. 去掉开头的 `>` 和 `Accession:Start-End` 部分
2. 识别特殊前缀：`MAG:` → `MAG_`，`Candidatus` → `Candidatus_`，`[Mycoplasma]` → `Mycoplasma_`
3. 从标题中提取**前两个有意义的词**作为物种名（属 + 种）
4. 遇到 `strain`、`isolate`、`gene`、`16S`、`partial`、`chromosome` 等分隔词时停止
5. 特殊处理 `Uncultured XXX`、`M.xxx` 缩写、`sp.` 等格式

**示例：**

| 原始标题 | 提取的物种名 |
|---------|-------------|
| `CP145105.1:169996-171484 Mycoplasmoides genitalium strain 75956 chromosome, complete genome` | `Mycoplasmoides_genitalium` |
| `OM509943.1:30-1518 Mycoplasma genitalium isolate D57 16S ribosomal RNA gene, partial sequence` | `Mycoplasma_genitalium` |
| `MAG: Mycoplasma sp. B17 chromosome` | `MAG_Mycoplasma_sp.` |
| `Uncultured bacterium clone AF2-03-1 16S ribosomal RNA gene, partial sequence` | `Uncultured_bacterium` |
| `[Mycoplasma] imitans strain 4229 16S ribosomal RNA, partial sequence` | `Mycoplasma_imitans` |

**文件名格式：** `{Accession}_{物种名}.fasta`

**文件内容：** 保留原始 FASTA 头部（含 `>`），序列每 80 个碱基换行。

---

## 配置文件说明

`config.json` 包含所有可调参数：

```json
{
    "input_file": "Mycoplasmoides pneumoniae_16s_blast.txt",
    "max_seq_length": 5000,
    "filter_keywords": ["synthetic", " partial"],
    "fasta_line_width": 80
}
```

| 参数 | 默认值 | 说明 |
|------|--------|------|
| `input_file` | `Mycoplasmoides pneumoniae_16s_blast.txt` | 输入文件名（放在 `config.json` 同目录下） |
| `max_seq_length` | `5000` | 序列长度上限（bp），超过此长度的被剔除 |
| `filter_keywords` | `["synthetic", " partial"]` | 标题中含这些关键词的序列被剔除（不区分大小写） |
| `fasta_line_width` | `80` | 输出 FASTA 文件每行碱基数 |

> `classified_seqs` 输出目录固定创建在**输入文件所在路径**下，无需配置。

如需修改参数，直接用文本编辑器打开 `config.json` 修改即可，**无需改动 Python 代码**。

---

## 依赖

- Python 3.6+
- 标准库（json, re, os, shutil），**无需安装任何第三方包**
