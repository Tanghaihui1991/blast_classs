#!/usr/bin/env python3
"""
BLAST 结果 — 序列分类整理工具

处理 BLAST 输出的 FASTA 格式结果文件：
1. 按关键词过滤标题（如 Synthetic / partial）
2. 按序列长度过滤
3. 按 Accession 去重
4. 按物种名（属+种，两个字段）自动分类建文件夹
5. 每条序列保存为独立的 FASTA 文件
"""

import re
import os
import json
import shutil

# =================== 加载配置 ===================
# 配置文件始终与脚本同在
SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
CONFIG_PATH = os.path.join(SCRIPT_DIR, "config.json")

# 读入配置文件，将全文中所有反斜杠替换为正斜杠再解析 JSON
# 这样用户在配置 Windows 路径时可以直接写 C:\xxx 而不需要双写
BS = chr(92)  # 反斜杠字符
with open(CONFIG_PATH, 'r', encoding='utf-8') as f:
    cfg = json.loads(f.read().replace(BS, '/'))

# 输入文件路径
raw_path = cfg["input_file"]
if not os.path.isabs(raw_path):
    raw_path = os.path.join(SCRIPT_DIR, raw_path)
INPUT_FILE = os.path.normpath(raw_path)
# 输出目录：始终放在输入文件所在的文件夹下
INPUT_DIR   = os.path.dirname(os.path.abspath(INPUT_FILE))
OUTPUT_DIR  = os.path.join(INPUT_DIR, "classified_seqs")

MAX_LEN     = cfg["max_seq_length"]
KEYWORDS    = cfg["filter_keywords"]
LINE_WIDTH  = cfg.get("fasta_line_width", 80)
# ================================================


def get_two_field_species(header):
    """
    从 FASTA 头部提取两级物种名（属+种）。

    返回格式示例:
      Mycoplasma_genitalium
      Uncultured_bacterium
      Mycoplasma_sp.
      MAG_Mycoplasma_sp.
      Candidatus_Mycoplasma_girerdii
    """
    h = header.lstrip('>')

    # 去掉 ACCESSION:START-END 部分，仅保留标题部分
    h = re.sub(r'^[\w.]+\:\d+\-\d+\s+', '', h)

    # 处理特殊前缀
    prefix = ''
    h_lower = h.lower()
    if h_lower.startswith('mag: '):
        prefix = 'MAG_'
        h = h[5:]
    elif h_lower.startswith('candidatus '):
        prefix = 'Candidatus_'
        h = h[11:]

    # 处理 [Mycoplasma] 等带括号的格式
    bracket_match = re.match(r'^\[([^\]]+)\]\s+', h)
    if bracket_match:
        prefix = bracket_match.group(1) + '_'
        h = h[bracket_match.end():]

    # 将连续的空白压缩为单个空格
    h = re.sub(r'\s+', ' ', h).strip()

    # 物种名后常见的分隔词（表示物种名到此结束）
    cutoff_words = {
        'strain', 'isolate', 'serovar', 'clone', 'gene', '16S', '16s',
        'rRNA', 'ribosomal', 'complete', 'partial', 'chromosome',
        'DNA', 'genome', 'region', 'sequence'
    }

    words = h.split()

    # ----- 处理 "Uncultured XXX" 格式 -----
    if words and words[0].lower() == 'uncultured':
        if len(words) >= 2 and words[1].lower() in (
                'bacterium', 'firmicutes', 'mollicutes',
                'mycoplasma', 'mycoplasmatales',
                'ureaplasma', 'rumen', 'bacillus'):
            return f"Uncultured_{words[1]}"
        return "Uncultured_organism"

    # ----- 处理缩写的 M.xxx 格式（如 M.gallisepticum）-----
    if re.match(r'^[A-Z]\.\w+$', words[0]):
        base = words[0]
        if len(words) >= 2 and words[1][0].islower() and words[1].lower() not in cutoff_words:
            return f"{base}_{words[1]}"
        return base

    # ----- 一般物种名提取：取前两个有意义的词 -----
    genus = ''
    species = ''
    for w in words:
        w_lower = w.lower()
        if w_lower in cutoff_words:
            break
        if not genus:
            genus = w
        elif not species:
            if w_lower in ('sp', 'sp.'):
                species = 'sp.'
                break
            species = w
            break
        else:
            break

    if not genus:
        return None
    if species:
        return prefix + f"{genus}_{species}"
    return prefix + genus


def process():
    print(f"配置文件: {CONFIG_PATH}")
    print(f"输入文件: {INPUT_FILE}")
    print(f"输出目录: {OUTPUT_DIR}")
    print(f"长度上限: {MAX_LEN} bp")
    print(f"过滤关键词: {KEYWORDS}")
    print()

    # ----- 读取文件 -----
    with open(INPUT_FILE, 'r', encoding='utf-8') as f:
        content = f.read()

    # ----- 按 FASTA 条目分割 -----
    entries = re.split(r'^(?=>)', content, flags=re.MULTILINE)
    entries = [e for e in entries if e.strip()]
    if entries and not entries[0].startswith('>'):
        entries = entries[1:]

    total_raw = len(entries)
    print(f"共读取到 {total_raw} 条序列")

    # ========== 第1步：关键词过滤 ==========
    filtered_kw = []
    removed_kw = 0
    kw_lower = [k.lower() for k in KEYWORDS]
    for entry in entries:
        first_line = entry.strip().split('\n')[0].lower()
        if any(k in first_line for k in kw_lower):
            removed_kw += 1
        else:
            filtered_kw.append(entry.strip())

    print(f"关键词过滤: 移除 {removed_kw} 条, 保留 {len(filtered_kw)} 条")

    # ========== 第2步：长度过滤 ==========
    filtered_len = []
    all_lens = []
    for entry in filtered_kw:
        lines = entry.split('\n')
        seq = ''.join(lines[1:]).replace(' ', '').replace('\r', '')
        l = len(seq)
        all_lens.append(l)
        if l <= MAX_LEN:
            filtered_len.append((entry, l))

    print(f"长度过滤 (≤{MAX_LEN}bp): 保留 {len(filtered_len)} 条, "
          f"实际范围 {min(all_lens)}–{max(all_lens)} bp")

    # ========== 第3步：Accession 去重 ==========
    seen = set()
    dedup = []
    for entry, seq_len in filtered_len:
        first_line = entry.split('\n')[0].lstrip('>')
        m = re.match(r'^([\w.]+)', first_line)
        acc = m.group(1) if m else ''
        if acc not in seen:
            seen.add(acc)
            dedup.append((entry, seq_len))

    print(f"Accession 去重: {len(dedup)} 条 (去掉了 {len(filtered_len) - len(dedup)} 条重复)")

    # ========== 第4步：按物种分类输出 ==========
    if os.path.exists(OUTPUT_DIR):
        shutil.rmtree(OUTPUT_DIR)
    os.makedirs(OUTPUT_DIR)

    # 按物种分组
    species_groups = {}  # species_name -> [(entry, seq_len, acc)]
    for entry, seq_len in dedup:
        first_line = entry.split('\n')[0].lstrip('>')
        species = get_two_field_species(first_line)
        if not species:
            continue

        m = re.match(r'^([\w.]+)', first_line)
        acc = m.group(1) if m else 'unknown'

        species_groups.setdefault(species, []).append((entry, seq_len, acc))

    # 输出到文件夹
    total_saved = 0
    print(f"\n共识别到 {len(species_groups)} 个物种分类：")
    for species in sorted(species_groups.keys()):
        entries_list = species_groups[species]
        count = len(entries_list)

        sp_dir = os.path.join(OUTPUT_DIR, species)
        os.makedirs(sp_dir, exist_ok=True)

        for entry, seq_len, acc in entries_list:
            lines = entry.strip().split('\n')
            header = lines[0]
            seq = ''.join(lines[1:]).replace(' ', '').replace('\r', '')

            filename = f"{acc}_{species}.fasta"
            filepath = os.path.join(sp_dir, filename)

            with open(filepath, 'w', encoding='utf-8') as f:
                f.write(header + '\n')
                for i in range(0, len(seq), LINE_WIDTH):
                    f.write(seq[i:i + LINE_WIDTH] + '\n')

            total_saved += 1

        print(f"  [{count:3d}条] {species}")

    print(f"\n完成！共保存 {total_saved} 条序列到 {len(species_groups)} 个物种文件夹")
    print(f"输出目录: {os.path.abspath(OUTPUT_DIR)}")


if __name__ == '__main__':
    process()
