import os
import re
import tkinter as tk
from tkinter import ttk, messagebox, filedialog, scrolledtext

import pandas as pd
from Bio.Seq import Seq
from Bio.SeqUtils import MeltingTemp as mt

# ================= 1. 密码子偏好性表及遗传密码 =================
CODON_TABLES = {
    'Human': {
        'A': 'GCC', 'C': 'TGC', 'D': 'GAC', 'E': 'GAG', 'F': 'TTC',
        'G': 'GGC', 'H': 'CAC', 'I': 'ATC', 'K': 'AAG', 'L': 'CTG',
        'M': 'ATG', 'N': 'AAC', 'P': 'CCC', 'Q': 'CAG', 'R': 'CGC',
        'S': 'AGC', 'T': 'ACC', 'V': 'GTG', 'W': 'TGG', 'Y': 'TAC', '*': 'TGA'
    },
    'E.coli': {
        'A': 'GCG', 'C': 'TGC', 'D': 'GAT', 'E': 'GAA', 'F': 'TTT',
        'G': 'GGC', 'H': 'CAT', 'I': 'ATT', 'K': 'AAA', 'L': 'CTG',
        'M': 'ATG', 'N': 'AAC', 'P': 'CCG', 'Q': 'CAG', 'R': 'CGC',
        'S': 'AGC', 'T': 'ACC', 'V': 'GTG', 'W': 'TGG', 'Y': 'TAT', '*': 'TAA'
    },
    'Yeast': {
        'A': 'GCT', 'C': 'TGT', 'D': 'GAT', 'E': 'GAA', 'F': 'TTT',
        'G': 'GGT', 'H': 'CAT', 'I': 'ATT', 'K': 'AAG', 'L': 'TTG',
        'M': 'ATG', 'N': 'AAC', 'P': 'CCA', 'Q': 'CAA', 'R': 'AGA',
        'S': 'TCT', 'T': 'ACT', 'V': 'GTT', 'W': 'TGG', 'Y': 'TAT', '*': 'TAA'
    }
}

STANDARD_GENETIC_CODE = {
    'TTT': 'F', 'TTC': 'F', 'TTA': 'L', 'TTG': 'L', 'TCT': 'S', 'TCC': 'S', 'TCA': 'S', 'TCG': 'S',
    'TAT': 'Y', 'TAC': 'Y', 'TAA': '*', 'TAG': '*', 'TGT': 'C', 'TGC': 'C', 'TGA': '*', 'TGG': 'W',
    'CTT': 'L', 'CTC': 'L', 'CTA': 'L', 'CTG': 'L', 'CCT': 'P', 'CCC': 'P', 'CCA': 'P', 'CCG': 'P',
    'CAT': 'H', 'CAC': 'H', 'CAA': 'Q', 'CAG': 'Q', 'CGT': 'R', 'CGC': 'R', 'CGA': 'R', 'CGG': 'R',
    'ATT': 'I', 'ATC': 'I', 'ATA': 'I', 'ATG': 'M', 'ACT': 'T', 'ACC': 'T', 'ACA': 'T', 'ACG': 'T',
    'AAT': 'N', 'AAC': 'N', 'AAA': 'K', 'AAG': 'K', 'AGT': 'S', 'AGC': 'S', 'AGA': 'R', 'AGG': 'R',
    'GTT': 'V', 'GTC': 'V', 'GTA': 'V', 'GTG': 'V', 'GCT': 'A', 'GCC': 'A', 'GCA': 'A', 'GCG': 'A',
    'GAT': 'D', 'GAC': 'D', 'GAA': 'E', 'GAG': 'E', 'GGT': 'G', 'GGC': 'G', 'GGA': 'G', 'GGG': 'G'
}


def parse_aa_mutation_map(raw_str):
    pairs = re.findall(r'([A-Za-z\*])\s*->\s*([A-Za-z\*])', raw_str)
    return {src.upper(): dst.upper() for src, dst in pairs}


# ================= 2. 引物核心计算引擎 =================
def get_all_candidates(full_seq, start_idx, direction):
    """生成结合区候选序列"""
    candidates = []
    for seq_len in range(15, 60):
        if direction == 1:
            end_idx = start_idx + seq_len
            if end_idx > len(full_seq): break
            binding = full_seq[start_idx: end_idx]
            has_gc_clamp = binding[-1].upper() in ['C', 'G']
        else:
            slice_start = start_idx - seq_len
            if slice_start < 0: break
            binding = full_seq[slice_start: start_idx]
            has_gc_clamp = binding[0].upper() in ['C', 'G']

        tm = mt.Tm_NN(binding, nn_table=mt.DNA_NN3, saltcorr=5, dnac1=250, dnac2=250, Na=50)
        candidates.append({'seq': binding, 'tm': tm, 'gc': has_gc_clamp, 'len': seq_len})
    return candidates


def get_best_primer_pair(fp_candidates, rp_candidates):
    fp_gc = [c for c in fp_candidates if c['gc']]
    rp_gc = [c for c in rp_candidates if c['gc']]
    fp_warn, rp_warn = "", ""

    if not fp_gc:
        if fp_candidates:
            fp_gc = [fp_candidates[len(fp_candidates) // 2]]; fp_warn = "CRITICAL: No GC clamp for FP"
        else:
            return None
    if not rp_gc:
        if rp_candidates:
            rp_gc = [rp_candidates[len(rp_candidates) // 2]]; rp_warn = "CRITICAL: No GC clamp for RP"
        else:
            return None

    pairs = []
    for f in fp_gc:
        for r in rp_gc:
            dtm = abs(f['tm'] - r['tm'])
            f_bounds = 24 <= f['len'] <= 36 and 58.0 <= f['tm'] <= 68.0
            r_bounds = 24 <= r['len'] <= 36 and 58.0 <= r['tm'] <= 68.0
            pairs.append({
                'fp': f, 'rp': r, 'dtm': dtm,
                'dtm_valid': dtm <= 3.0, 'bounds_valid': f_bounds and r_bounds,
                'f_bounds': f_bounds, 'r_bounds': r_bounds
            })

    def score(p):
        pen = 0
        for c in [p['fp'], p['rp']]:
            if c['len'] < 24:
                pen += (24 - c['len'])
            elif c['len'] > 36:
                pen += (c['len'] - 36)
            if c['tm'] < 58.0:
                pen += (58.0 - c['tm'])
            elif c['tm'] > 68.0:
                pen += (68.0 - c['tm'])
        return pen

    tier1 = [p for p in pairs if p['dtm_valid'] and p['bounds_valid']]
    if tier1: return min(tier1, key=lambda x: x['fp']['len'] + x['rp']['len']), fp_warn, rp_warn
    tier2 = [p for p in pairs if p['dtm_valid'] and not p['bounds_valid']]
    if tier2: return min(tier2, key=score), fp_warn, rp_warn
    tier3 = [p for p in pairs if not p['dtm_valid'] and p['bounds_valid']]
    if tier3: return min(tier3, key=lambda x: x['dtm']), fp_warn, rp_warn

    return min(pairs, key=lambda x: (x['dtm'], score(x))), fp_warn, rp_warn


def run_primer_engine(mut_seq_str, cluster_start, cluster_end):
    """
    统一引物引擎：严格限制整条组装引物的总长度 <= 59bp
    """
    fp_bind_start = cluster_end
    rp_bind_start = cluster_start

    fp_cands = get_all_candidates(mut_seq_str, fp_bind_start, direction=1)
    rp_cands = get_all_candidates(mut_seq_str, rp_bind_start, direction=-1)

    pair_result = get_best_primer_pair(fp_cands, rp_cands)
    if not pair_result: return None

    best_pair, fp_warn, rp_warn = pair_result
    fp_bind_len = best_pair['fp']['len']
    fp_tm = best_pair['fp']['tm']
    rp_bind_len = best_pair['rp']['len']
    rp_tm = best_pair['rp']['tm']

    target_overlap_tm = min(fp_tm, rp_tm) - 5.0
    cluster_len = cluster_end - cluster_start

    min_L = max(15, cluster_len)
    max_L = max(45, cluster_len + 15)

    candidates_overlap = []
    for L in range(min_L, max_L + 1):
        min_o_start = max(0, cluster_end - L)
        max_o_start = min(cluster_start, len(mut_seq_str) - L)
        if min_o_start > max_o_start: continue
        for o_start in range(min_o_start, max_o_start + 1):
            o_seq = mut_seq_str[o_start: o_start + L]
            tm = mt.Tm_NN(o_seq, nn_table=mt.DNA_NN3, saltcorr=5, dnac1=250, dnac2=250, Na=50)
            candidates_overlap.append({'seq': o_seq, 'tm': tm, 'start': o_start, 'end': o_start + L, 'len': L})

    warnings = []
    if fp_warn: warnings.append(fp_warn)
    if rp_warn: warnings.append(rp_warn)
    if not best_pair['dtm_valid']: warnings.append(f"Pair dTm ({round(best_pair['dtm'], 1)}C) > 3C limit")

    if not candidates_overlap: return None

    # 💡 【重大更新】：过滤重叠区，必须保证拼装后的单条引物总长度严格 <= 59bp
    strict_overlap_cands = []
    for c in candidates_overlap:
        final_fp_len = cluster_end + fp_bind_len - c['start']
        final_rp_len = c['end'] - cluster_start + rp_bind_len
        if final_fp_len <= 59 and final_rp_len <= 59:
            strict_overlap_cands.append(c)

    # 边界情况处理：如果因为极其特殊的长片段突变导致无法完美卡在59bp内，则优先挑选总长最短的
    if strict_overlap_cands:
        best_overlap = min(strict_overlap_cands, key=lambda c: abs(c['tm'] - target_overlap_tm))
    else:
        best_overlap = min(candidates_overlap, key=lambda c: max(cluster_end + fp_bind_len - c['start'],
                                                                 c['end'] - cluster_start + rp_bind_len))
        warnings.append("⚠️ CRITICAL: 突变区间过大或约束过紧，引物被迫调整至最接近59bp的极限长度")

    if best_overlap['tm'] > target_overlap_tm + 3.0:
        warnings.append(f"Overlap Tm ({round(best_overlap['tm'], 1)}C) is notably higher than ideal target.")

    fp_seq = mut_seq_str[best_overlap['start']: cluster_end + fp_bind_len]
    rp_seq_raw = mut_seq_str[cluster_start - rp_bind_len: best_overlap['end']]
    rp_seq = str(Seq(rp_seq_raw).reverse_complement())

    return fp_seq, fp_tm, rp_seq, rp_tm, best_overlap['tm'], best_pair['dtm'], warnings


# ================= 3. GUI 视窗应用开发 =================
class PrimerDesignerApp:
    def __init__(self, window):
        self.root = window
        self.root.title("Sci-Tools：Mutant Primer Design Studio v2")
        self.root.geometry("820x760")
        self.save_dir = tk.StringVar(value=os.getcwd())
        self.create_widgets()

    def log(self, message):
        self.txt_log.insert(tk.END, message + "\n")
        self.txt_log.see(tk.END)

    def select_folder(self):
        folder = filedialog.askdirectory()
        if folder: self.save_dir.set(folder)

    def create_widgets(self):
        frame_global = tk.LabelFrame(self.root, text=" 全局配置区域 ", font=("Arial", 10, "bold"), padx=10, pady=5)
        frame_global.pack(fill=tk.X, padx=15, pady=5)

        tk.Label(frame_global, text="表达宿主偏好:").grid(row=0, column=0, sticky=tk.W, pady=2)
        self.combo_species = ttk.Combobox(frame_global, values=["E.coli", "Human", "Yeast"], width=10, state="readonly")
        self.combo_species.set("Human")
        self.combo_species.grid(row=0, column=1, sticky=tk.W, padx=5)

        tk.Label(frame_global, text="起始流水号:").grid(row=0, column=2, sticky=tk.W, padx=15)
        self.entry_start_id = tk.Entry(frame_global, width=8)
        self.entry_start_id.insert(0, "101")
        self.entry_start_id.grid(row=0, column=3, sticky=tk.W)

        tk.Label(frame_global, text="实验/样本名:").grid(row=0, column=4, sticky=tk.W, padx=15)
        self.entry_exp_name = tk.Entry(frame_global, width=12)
        self.entry_exp_name.insert(0, "Exp01")
        self.entry_exp_name.grid(row=0, column=5, sticky=tk.W)

        tk.Label(frame_global, text="保存文件夹:").grid(row=1, column=0, sticky=tk.W, pady=5)
        tk.Entry(frame_global, textvariable=self.save_dir, width=58).grid(row=1, column=1, columnspan=4, sticky=tk.W,
                                                                          padx=5)
        tk.Button(frame_global, text="浏览...", command=self.select_folder).grid(row=1, column=5, sticky=tk.W)

        frame_seq = tk.LabelFrame(self.root, text=" DNA CDS 序列输入（严格从起始密码子第1位碱基开始） ",
                                  font=("Arial", 10), padx=10, pady=5)
        frame_seq.pack(fill=tk.BOTH, padx=15, pady=5)
        self.txt_seq = scrolledtext.ScrolledText(frame_seq, height=5, font=("Consolas", 10))
        self.txt_seq.pack(fill=tk.BOTH, expand=True)
        self.txt_seq.insert(tk.END, "ATG TCG TCG TCG AAA TAC ACG GGG CCC CTG TTA TAA")

        self.notebook = ttk.Notebook(self.root)
        self.notebook.pack(fill=tk.X, padx=15, pady=5)

        # 模式 A
        self.tab_a = tk.Frame(self.notebook, padx=10, pady=10)
        self.notebook.add(self.tab_a, text=" 模式A：旧密码子换高频 ")
        tk.Label(self.tab_a, text="输入目标密码子(多个用逗号/空格隔开):", font=("Arial", 9, "bold")).pack(anchor=tk.W)
        self.entry_codons = tk.Entry(self.tab_a, font=("Consolas", 11))
        self.entry_codons.pack(fill=tk.X, pady=5)
        self.entry_codons.insert(0, "TCG, CTG")

        # 模式 B
        self.tab_b = tk.Frame(self.notebook, padx=10, pady=10)
        self.notebook.add(self.tab_b, text=" 模式B：单点精准突变 ")
        tk.Label(self.tab_b, text="输入突变标签(多个用逗号/空格隔开，如 S2A, S4T):", font=("Arial", 9, "bold")).pack(
            anchor=tk.W)
        self.entry_mutations = tk.Entry(self.tab_b, font=("Consolas", 11))
        self.entry_mutations.pack(fill=tk.X, pady=5)
        self.entry_mutations.insert(0, "S2A, S4T, L9W")

        # 模式 C
        self.tab_c = tk.Frame(self.notebook, padx=10, pady=10)
        self.notebook.add(self.tab_c, text=" 模式C：多对多批量转换(独立引物) ")
        tk.Label(self.tab_c, text="输入氨基酸突变映射映射对 (多个用逗号或空格隔开，如 S->A, T->G):",
                 font=("Arial", 9, "bold")).pack(anchor=tk.W)
        self.entry_aa_map_c = tk.Entry(self.tab_c, font=("Consolas", 11))
        self.entry_aa_map_c.pack(fill=tk.X, pady=5)
        self.entry_aa_map_c.insert(0, "S->A, T->G")

        # 模式 D
        self.tab_d = tk.Frame(self.notebook, padx=10, pady=10)
        self.notebook.add(self.tab_d, text=" 模式D：多对多批量合并(智能成簇) ")

        frame_d_top = tk.Frame(self.tab_d)
        frame_d_top.pack(fill=tk.X)
        tk.Label(frame_d_top, text="输入氨基酸突变映射映射对 (多个用逗号或空格隔开，如 S->A, T->G):",
                 font=("Arial", 9, "bold")).pack(anchor=tk.W)
        self.entry_aa_map_d = tk.Entry(frame_d_top, font=("Consolas", 11))
        self.entry_aa_map_d.pack(fill=tk.X, pady=5)
        self.entry_aa_map_d.insert(0, "S->A, T->G")

        frame_d_bot = tk.Frame(self.tab_d)
        frame_d_bot.pack(anchor=tk.W, pady=2)
        tk.Label(frame_d_bot, text="合并跨度阈值(bp):", font=("Arial", 9, "bold"), fg="#D32F2F").grid(row=0, column=0,
                                                                                                      sticky=tk.W)
        self.entry_max_width = tk.Entry(frame_d_bot, font=("Consolas", 11), width=6)
        self.entry_max_width.insert(0, "30")
        self.entry_max_width.grid(row=0, column=1, padx=5)

        btn_run = tk.Button(self.root, text="🚀 启动智能流水线并导出 Excel", font=("Arial", 11, "bold"), bg="#4CAF50",
                            fg="white", height=2, command=self.execute_design)
        btn_run.pack(fill=tk.X, padx=15, pady=8)

        frame_log = tk.LabelFrame(self.root, text=" 系统运行日志与警报面板 ", font=("Arial", 10))
        frame_log.pack(fill=tk.BOTH, expand=True, padx=15, pady=5)
        self.txt_log = scrolledtext.ScrolledText(frame_log, font=("Consolas", 9), bg="#F8F9FA", fg="#333333")
        self.txt_log.pack(fill=tk.BOTH, expand=True)

    def execute_design(self):
        full_seq = re.sub(r'[^A-Za-z]', '', self.txt_seq.get("1.0", tk.END)).upper()
        if not full_seq:
            messagebox.showerror("错误", "请输入有效的 DNA 序列！")
            return

        species = self.combo_species.get()
        codon_table = CODON_TABLES[species]

        try:
            current_id = int(self.entry_start_id.get().strip())
        except ValueError:
            messagebox.showerror("错误", "流水号必须是整数数字！")
            return

        exp_name = self.entry_exp_name.get().strip()
        save_directory = self.save_dir.get().strip()
        start_id = current_id
        results = []

        self.txt_log.delete("1.0", tk.END)
        self.log(f"▶ 初始化实验项目: {exp_name} (偏好宿主: {species})")

        active_tab_index = self.notebook.index(self.notebook.select())

        # ==================== 运行模式 A ====================
        if active_tab_index == 0:
            raw_input = self.entry_codons.get()
            target_codons = [c.upper().strip() for c in re.split(r'[\s,，;；]+', raw_input) if len(c.strip()) == 3]
            if not target_codons:
                messagebox.showerror("错误", "请输入有效的三联密码子！")
                return
            self.log(f"📋 执行模式 A (密码子自动优化筛选)")
            for i in range(0, len(full_seq), 3):
                codon = full_seq[i:i + 3]
                if len(codon) < 3: continue
                if codon in target_codons:
                    aa_pos = (i // 3) + 1
                    aa = STANDARD_GENETIC_CODE.get(codon, None)
                    if not aa: continue
                    optimal_mut_codon = codon_table[aa]
                    if codon == optimal_mut_codon: continue
                    self.log(f" ⚡ 发现待优化位点：第 {aa_pos} 位 aa [{codon} -> {optimal_mut_codon}]")
                    mut_seq_str = full_seq[:i] + optimal_mut_codon + full_seq[i + 3:]
                    engine_res = run_primer_engine(mut_seq_str, i, i + 3)
                    if not engine_res: continue
                    fp_seq, fp_tm, rp_seq, rp_tm, overlap_tm, pair_dtm, warnings = engine_res
                    results.append({'Primer_ID': f"{current_id} {exp_name}-{codon}-{aa_pos}-{optimal_mut_codon}-F",
                                    'Mode': 'Codon_Opt', 'Position': aa_pos, 'Sequence (5\'->3\')': fp_seq,
                                    'Length': len(fp_seq), 'Binding_Tm (°C)': round(fp_tm, 1),
                                    'Overlap_Tm (°C)': round(overlap_tm, 1), 'Pair_dTm (°C)': round(pair_dtm, 1),
                                    'Warnings': " | ".join(warnings) if warnings else "None"})
                    current_id += 1
                    results.append({'Primer_ID': f"{current_id} {exp_name}-{codon}-{aa_pos}-{optimal_mut_codon}-R",
                                    'Mode': 'Codon_Opt', 'Position': aa_pos, 'Sequence (5\'->3\')': rp_seq,
                                    'Length': len(rp_seq), 'Binding_Tm (°C)': round(rp_tm, 1),
                                    'Overlap_Tm (°C)': round(overlap_tm, 1), 'Pair_dTm (°C)': round(pair_dtm, 1),
                                    'Warnings': " | ".join(warnings) if warnings else "None"})
                    current_id += 1

        # ==================== 运行模式 B ====================
        elif active_tab_index == 1:
            raw_input = self.entry_mutations.get()
            mutation_list = [m.upper().strip() for m in re.split(r'[\s,，;；]+', raw_input) if m.strip()]
            if not mutation_list:
                messagebox.showerror("错误", "请输入特定点突变标签！")
                return
            self.log(f"📋 执行模式 B (定向精准突变设计)")
            for mut_tag in mutation_list:
                match = re.match(r'^([a-zA-Z])(\d+)([a-zA-Z\*])$', mut_tag)
                if not match: continue
                pos = int(match.group(2))
                mut_aa = match.group(3)
                codon_start = (pos - 1) * 3
                if codon_start + 3 > len(full_seq): continue
                original_codon = full_seq[codon_start:codon_start + 3]
                optimal_mut_codon = codon_table.get(mut_aa, None)
                if not optimal_mut_codon or original_codon == optimal_mut_codon: continue
                self.log(f" ⚡ 响应突变命令 {mut_tag}: [{original_codon} -> {optimal_mut_codon}]")
                mut_seq_str = full_seq[:codon_start] + optimal_mut_codon + full_seq[codon_start + 3:]
                engine_res = run_primer_engine(mut_seq_str, codon_start, codon_start + 3)
                if not engine_res: continue
                fp_seq, fp_tm, rp_seq, rp_tm, overlap_tm, pair_dtm, warnings = engine_res
                results.append({'Primer_ID': f"{current_id} {exp_name}-{original_codon}-{pos}-{optimal_mut_codon}-F",
                                'Mode': f'Mut({mut_tag})', 'Position': pos, 'Sequence (5\'->3\')': fp_seq,
                                'Length': len(fp_seq), 'Binding_Tm (°C)': round(fp_tm, 1),
                                'Overlap_Tm (°C)': round(overlap_tm, 1), 'Pair_dTm (°C)': round(pair_dtm, 1),
                                'Warnings': " | ".join(warnings) if warnings else "None"})
                current_id += 1
                results.append({'Primer_ID': f"{current_id} {exp_name}-{original_codon}-{pos}-{optimal_mut_codon}-R",
                                'Mode': f'Mut({mut_tag})', 'Position': pos, 'Sequence (5\'->3\')': rp_seq,
                                'Length': len(rp_seq), 'Binding_Tm (°C)': round(rp_tm, 1),
                                'Overlap_Tm (°C)': round(overlap_tm, 1), 'Pair_dTm (°C)': round(pair_dtm, 1),
                                'Warnings': " | ".join(warnings) if warnings else "None"})
                current_id += 1

        # ==================== 运行模式 C ====================
        elif active_tab_index == 2:
            aa_map = parse_aa_mutation_map(self.entry_aa_map_c.get())
            if not aa_map:
                messagebox.showerror("错误", "模式 C 下请输入有效的氨基酸映射关系！")
                return
            self.log(f"📋 执行模式 C (多对多独立批量转换)")

            for i in range(0, len(full_seq), 3):
                codon = full_seq[i:i + 3]
                if len(codon) < 3: continue
                current_aa = STANDARD_GENETIC_CODE.get(codon)

                if current_aa in aa_map:
                    dst_aa = aa_map[current_aa]
                    optimal_mut_codon = codon_table[dst_aa]
                    if codon == optimal_mut_codon: continue

                    aa_pos = (i // 3) + 1
                    self.log(f" ⚡ 匹配位点：第 {aa_pos} 位 aa [{codon}({current_aa}) -> {optimal_mut_codon}({dst_aa})]")
                    mut_seq_str = full_seq[:i] + optimal_mut_codon + full_seq[i + 3:]
                    engine_res = run_primer_engine(mut_seq_str, i, i + 3)
                    if not engine_res: continue
                    fp_seq, fp_tm, rp_seq, rp_tm, overlap_tm, pair_dtm, warnings = engine_res

                    results.append({'Primer_ID': f"{current_id} {exp_name}-{codon}-{aa_pos}-{optimal_mut_codon}-F",
                                    'Mode': f'Multi_AA_Scan({current_aa}->{dst_aa})', 'Position': aa_pos,
                                    'Sequence (5\'->3\')': fp_seq, 'Length': len(fp_seq),
                                    'Binding_Tm (°C)': round(fp_tm, 1), 'Overlap_Tm (°C)': round(overlap_tm, 1),
                                    'Pair_dTm (°C)': round(pair_dtm, 1),
                                    'Warnings': " | ".join(warnings) if warnings else "None"})
                    current_id += 1
                    results.append({'Primer_ID': f"{current_id} {exp_name}-{codon}-{aa_pos}-{optimal_mut_codon}-R",
                                    'Mode': f'Multi_AA_Scan({current_aa}->{dst_aa})', 'Position': aa_pos,
                                    'Sequence (5\'->3\')': rp_seq, 'Length': len(rp_seq),
                                    'Binding_Tm (°C)': round(rp_tm, 1), 'Overlap_Tm (°C)': round(overlap_tm, 1),
                                    'Pair_dTm (°C)': round(pair_dtm, 1),
                                    'Warnings': " | ".join(warnings) if warnings else "None"})
                    current_id += 1

        # ==================== 运行模式 D ====================
        else:
            aa_map = parse_aa_mutation_map(self.entry_aa_map_d.get())
            try:
                max_width = int(self.entry_max_width.get().strip())
            except ValueError:
                messagebox.showerror("错误", "合并阈值必须是一个整数！")
                return
            if not aa_map:
                messagebox.showerror("错误", "模式 D 下请输入有效的氨基酸映射关系！")
                return

            self.log(f"📋 执行模式 D (多对多智能簇合并)，最大跨度 {max_width} bp")

            target_indices = []
            for i in range(0, len(full_seq), 3):
                codon = full_seq[i:i + 3]
                if len(codon) < 3: continue
                current_aa = STANDARD_GENETIC_CODE.get(codon)
                if current_aa in aa_map:
                    dst_aa = aa_map[current_aa]
                    if codon != codon_table[dst_aa]:
                        target_indices.append(i)

            if not target_indices:
                self.log(" -> 没有找到符合多对多条件的需要优化的位点。")
                return

            clusters = []
            current_cluster = [target_indices[0]]
            for idx in target_indices[1:]:
                if (idx + 3) - current_cluster[0] <= max_width:
                    current_cluster.append(idx)
                else:
                    clusters.append(current_cluster)
                    current_cluster = [idx]
            clusters.append(current_cluster)

            for cluster in clusters:
                cluster_start = cluster[0]
                cluster_end = cluster[-1] + 3

                mut_seq_list = list(full_seq)
                src_aas, dst_aas, pos_list = [], [], []

                for idx in cluster:
                    c_codon = full_seq[idx:idx + 3]
                    c_aa = STANDARD_GENETIC_CODE[c_codon]
                    d_aa = aa_map[c_aa]
                    opt_codon = codon_table[d_aa]

                    mut_seq_list[idx:idx + 3] = list(opt_codon)
                    src_aas.append(c_aa)
                    dst_aas.append(d_aa)
                    pos_list.append((idx // 3) + 1)

                mut_seq_str = "".join(mut_seq_list)
                pos_str = "_".join(map(str, pos_list))
                src_str = "".join(src_aas)
                dst_str = "".join(dst_aas)

                if len(cluster) > 1:
                    self.log(f" 🎯 触发 [多对多聚类合并]: 位点 {pos_str} 合并突变 [{src_str} -> {dst_str}]...")
                else:
                    self.log(f" ⚡ 处理单一位点：第 {pos_str} 位 aa [{src_str} -> {dst_str}]")

                engine_res = run_primer_engine(mut_seq_str, cluster_start, cluster_end)
                if not engine_res:
                    self.log(f" ❌ 簇 {pos_str} 失败：引物引擎无法匹配到合适的可包裹重叠区。")
                    continue
                fp_seq, fp_tm, rp_seq, rp_tm, overlap_tm, pair_dtm, warnings = engine_res

                results.append(
                    {'Primer_ID': f"{current_id} {exp_name}-{src_str}-{pos_str}-{dst_str}-F", 'Mode': 'Multi_Cluster',
                     'Position': pos_str, 'Sequence (5\'->3\')': fp_seq, 'Length': len(fp_seq),
                     'Binding_Tm (°C)': round(fp_tm, 1), 'Overlap_Tm (°C)': round(overlap_tm, 1),
                     'Pair_dTm (°C)': round(pair_dtm, 1), 'Warnings': " | ".join(warnings) if warnings else "None"})
                current_id += 1
                results.append(
                    {'Primer_ID': f"{current_id} {exp_name}-{src_str}-{pos_str}-{dst_str}-R", 'Mode': 'Multi_Cluster',
                     'Position': pos_str, 'Sequence (5\'->3\')': rp_seq, 'Length': len(rp_seq),
                     'Binding_Tm (°C)': round(rp_tm, 1), 'Overlap_Tm (°C)': round(overlap_tm, 1),
                     'Pair_dTm (°C)': round(pair_dtm, 1), 'Warnings': " | ".join(warnings) if warnings else "None"})
                current_id += 1

        # ==================== 统一导出 ====================
        if results:
            output_file = os.path.join(save_directory, f"{exp_name}_multi_codon_primers.xlsx")
            try:
                out_df = pd.DataFrame(results)
                out_df.to_excel(output_file, index=False)
                self.log(f"\n🎉 引物工程大功告成！生成了 {current_id - start_id} 条引物。")
                self.log(f"💾 Excel 已导出: {output_file}")
                messagebox.showinfo("成功提示", f"引物设计完成！\nExcel 已生成至：\n{output_file}")
            except Exception as e:
                messagebox.showerror("导出错误", f"Excel 文件无法保存，原因: {str(e)}")
        else:
            self.log("\n 📭 结束：没有任何成功匹配的设计。")
            messagebox.showwarning("提示", "未生成任何引物，请查阅日志详情。")


if __name__ == "__main__":
    root_window = tk.Tk()
    app = PrimerDesignerApp(root_window)
    root_window.mainloop()