import pandas as pd
import pysam
import argparse
import numpy as np
from scipy import stats
import warnings
import ast
import numpy as np
from scipy.integrate import quad
from statsmodels.stats.multitest import multipletests

warnings.filterwarnings("ignore")


def count_haplotype(
    chrom, end, strand, bamfile, read_len_dict, snp_file_dict, base_minQ
):
    # read_len_dict read对应的polyA长度 readid:length
    # snp_file_dict snp位点信息 # pos0: rsid;A1;A2;MAF
    snp_bases = {}
    # snp_bases 存放的是snp位点 [pos0]:{read1:"A",read2:"A",read3:"T"}
    snp_pos_set = set(snp_file_dict.keys())
    if len(snp_pos_set) == 0:
        return None
    region_start = min(snp_pos_set)
    region_end = max(snp_pos_set) + 1

    with pysam.AlignmentFile(bamfile, "rb") as samfile:
        for pileupcolumn in samfile.pileup(
            chrom, region_start, region_end,
            min_base_quality=base_minQ,
            stepper="samtools",
            max_depth=50000,
            truncate=True,
        ):
            base_pos = pileupcolumn.reference_pos
            if base_pos not in snp_pos_set:
                continue
            seqs = [i.upper() for i in pileupcolumn.get_query_sequences()]
            if len(set([seq for seq in seqs if seq])) > 1:
                snp_bases[base_pos] = {
                    i: j for i, j in zip(pileupcolumn.get_query_names(), seqs)
                }
    if len(snp_bases) == 0:
        print(f"{chrom} {strand}中,没有杂合的snp被read覆盖")
        return None
    haplotype_df = pd.DataFrame(
        columns=[
            "chrom",
            "strand",
            "snp_pos_1base",
            "SNP",
            "A1",
            "A2",
            "MAF",
            "A1_len",
            "A2_len",
        ]
    )
    result = start_get_haplotypes(snp_bases, read_len_dict, snp_file_dict)
    if result is None:
        print(f"{chrom} {strand}中没有符合条件的snp")
        return None
    else:
        ith = 0
        for i in result:
            haplotype_df.loc[ith] = (
                chrom,
                strand,
                int(i[6]) + 1,
                i[4],
                i[0],
                i[1],
                i[5],
                i[2],
                i[3],
            )
            ith += 1
        return haplotype_df


def start_get_haplotypes(snp_bases, read_len_dict, snp_file_dict):
    res_l = []
    # snp_bases [pos0]:{read1:"A",read2:"A",read3:"T"}
    # read_len_dict readid:length
    for snp_pos, snp_base in snp_bases.items():
        # 筛选出snp覆盖的read有稳定性分数的read
        snp_base_filter = {
            key: value for key, value in snp_base.items() if key in read_len_dict
        }
        if len(snp_base_filter) == 0:
            continue
        res = get_haplotypes(snp_base_filter, read_len_dict, snp_file_dict[snp_pos])
        if res is not None:
            a1, a2, A1_len, A2_len, snpID, maf = res
            res_l.append([a1, a2, A1_len, A2_len, snpID, maf, snp_pos])
    if len(res_l) != 0:
        return res_l
    else:
        return None


def get_haplotypes(snp_base, read_len_dict, snp_file_dict_res):
    snpID, A1, A2, maf = snp_file_dict_res.split(";")[:4]
    maf = float(maf)
    A1_read = set(k for k, v in snp_base.items() if v == A1)
    A2_read = set(k for k, v in snp_base.items() if v == A2)
    if A1_read and A2_read:
        A1_len = [
            read_len_dict[read_id] for read_id in A1_read if read_id in read_len_dict
        ]
        A2_len = [
            read_len_dict[read_id] for read_id in A2_read if read_id in read_len_dict
        ]
        if len(A1_len) == 0 or len(A2_len) == 0:
            return None
        return A1, A2, A1_len, A2_len, snpID, maf
    else:
        return None


def jzs_bayes_factor(t_stat, n1, n2, r_scale=0.707):
    """
    JZS Bayes Factor for two-sample t-test (Rouder et al. 2009, Eq. 1).
    Log-space implementation, numerically stable, matches R BayesFactor::ttestBF.
    """
    nu = n1 + n2 - 2
    n_delta = (n1 * n2) / (n1 + n2)
    r2 = r_scale ** 2
    t2 = t_stat ** 2

    # H0 下的 log 边际似然(分母),作为归一化常数
    log_denom = -((nu + 1) / 2) * np.log1p(t2 / nu)

    # 变量替换 g = exp(u),du = dg/g
    # log integrand(u) = log f(g) + u  (其中 +u 来自 jacobian g)
    def log_integrand(u):
        g = np.exp(u)
        log_term1 = -0.5 * np.log1p(n_delta * g)
        log_term2 = -((nu + 1) / 2) * np.log1p(t2 / ((1 + n_delta * g) * nu))
        # IG(1/2, r^2/2) 的 log 密度: 0.5*log(r^2/2) - 0.5*log(pi) - 1.5*log(g) - r^2/(2g)
        log_prior = 0.5 * np.log(r2 / 2) - 0.5 * np.log(np.pi) - 1.5 * np.log(g) - r2 / (2 * g)
        return log_term1 + log_term2 + log_prior - log_denom + u  # +u 是 jacobian

    # 在 u 空间积分,有效区间约 [-20, 20] 已经足够
    integrand = lambda u: np.exp(log_integrand(u))
    bf10, _ = quad(integrand, -20, 20, limit=50)
    return bf10


def bayesian_plqtl_single_snp(row, random_seed=42):
    """
    基于JZS Bayes Factor的polyA尾长QTL检验
    """
    np.random.seed(random_seed)
    
    # 数据清理
    try:
        A1_l = ast.literal_eval(row['A1_len']) if isinstance(row['A1_len'], str) else row['A1_len']
        A2_l = ast.literal_eval(row['A2_len']) if isinstance(row['A2_len'], str) else row['A2_len']
    except:
        A1_l, A2_l = row['A1_len'], row['A2_len']
    
    A1_l = np.array(A1_l, dtype=np.float64)
    A2_l = np.array(A2_l, dtype=np.float64)
    A1_l = A1_l[(A1_l > 0) & np.isfinite(A1_l)]
    A2_l = A2_l[(A2_l > 0) & np.isfinite(A2_l)]
    
    if len(A1_l) < 5 or len(A2_l) < 5:
        return None
    
    # log变换
    log_A1 = np.log(A1_l)
    log_A2 = np.log(A2_l)
    
    n1, n2 = len(log_A1), len(log_A2)
    m1, m2 = np.mean(log_A1), np.mean(log_A2)
    s1, s2 = np.var(log_A1, ddof=1), np.var(log_A2, ddof=1)
    
    # 合并方差和t统计量
    sp2 = ((n1 - 1) * s1 + (n2 - 1) * s2) / (n1 + n2 - 2)
    if sp2 == 0:
        return None
    t_stat = (m1 - m2) / np.sqrt(sp2 * (1/n1 + 1/n2))
    
    # JZS Bayes Factor
    try:
        bf = jzs_bayes_factor(t_stat, n1, n2)
        if not np.isfinite(bf) or bf < 0:
            bf = np.nan
    except Exception:
        bf = np.nan
    
    # 效应量: Cohen's d
    cohens_d = (m1 - m2) / np.sqrt(sp2)
    
    # 效应量: log均值比 (原始尺度的均值比)
    raw_m1, raw_m2 = np.mean(A1_l), np.mean(A2_l)
    beta_est = np.log(raw_m1 / raw_m2) if raw_m1 > 0 and raw_m2 > 0 else 0
    se_est = np.sqrt(np.var(A1_l, ddof=1)/(n1 * raw_m1**2) + 
                     np.var(A2_l, ddof=1)/(n2 * raw_m2**2)) if raw_m1 > 0 and raw_m2 > 0 else 0
    
    # 频率派参考: Mann-Whitney U
    try:
        _, p_mw = stats.mannwhitneyu(A1_l, A2_l, alternative='two-sided')
    except:
        p_mw = 1.0

    return {
        'beta': beta_est,
        'SE': se_est,
        'cohens_d': cohens_d,
        'bayes_factor': bf,
        'p_mw': p_mw,
    }


def process_all_plqtl_data(haplotype_df, min_coverage, random_seed=42):
    # ===== 1. 数据质控 =====
    
    def count_valid_lengths(length_list):
        if isinstance(length_list, str):
            try:
                length_list = ast.literal_eval(length_list)
            except:
                return 0
        if not isinstance(length_list, (list, np.ndarray)):
            return 0
        lengths = np.array(length_list)
        return np.sum((lengths > 0) & np.isfinite(lengths))
    
    haplotype_df = haplotype_df.copy()
    haplotype_df['_n_A1'] = haplotype_df['A1_len'].apply(count_valid_lengths)
    haplotype_df['_n_A2'] = haplotype_df['A2_len'].apply(count_valid_lengths)
    haplotype_df['_total_cov'] = haplotype_df['_n_A1'] + haplotype_df['_n_A2']
    
    filtered_df = haplotype_df[haplotype_df['_total_cov'] >= min_coverage].copy()
    filtered_df = filtered_df.reset_index(drop=True)
    
    if len(filtered_df) == 0:
        print("警告: 没有SNP通过质控")
        return None
    
    filtered_df = filtered_df.drop(columns=['_n_A1', '_n_A2', '_total_cov'])
    
    # ===== 2. 遍历分析 =====
    results = []
    n_success = 0
    n_fail = 0
    
    for idx, row in filtered_df.iterrows():
        bayes_result = bayesian_plqtl_single_snp(
            row,
            random_seed=random_seed + idx
        )
        
        if bayes_result is not None:
            result = {
                'chrom': row['chrom'],
                'strand': row['strand'],
                'snp_pos_1base': row['snp_pos_1base'],
                'SNP': row['SNP'],
                'A1': row['A1'],
                'A2': row['A2'],
                'MAF': row['MAF'],
                'A1_len': row['A1_len'],
                'A2_len': row['A2_len'],
            }
            result.update(bayes_result)
            results.append(result)
            n_success += 1
        else:
            n_fail += 1

    
    if len(results) == 0:
        print("错误: 所有SNP分析都失败")
        return None
    
    results_df = pd.DataFrame(results)
    
    # ===== 3. FDR校正 =====
    _, fdr_values, _, _ = multipletests(results_df['p_mw'], method='fdr_bh')
    results_df['p_mw_fdr'] = fdr_values
    
    return results_df

def main(args=None):
    parser = argparse.ArgumentParser(
        description="Nanopore direct RNA data call plQTL(QTLs related to polyA tail length)."
    )
    parser.add_argument("-b", "--bam", type=str, help="bam file path")
    parser.add_argument(
        "--snp_info",
        type=str,
        help="processed snp txt file path. 需要是\t间隔的文件，里面需要有CHR SNP POS A1 A2 MAF这几列",
    )
    parser.add_argument("-o", "--outdirpre", type=str, help="outdir and pre")
    parser.add_argument(
        "-csv",
        "--polya_csv",
        type=str,
        help="*_APAread.csv路径，由nanornaqtl pheno polyA得到的结果",
    )
    parser.add_argument("-c", "--chrom", type=str, help="chromosome")
    parser.add_argument("-s", "--strand", type=str, help="different strand processing")
    parser.add_argument("--geno_size", type=str, help="genome size file path")
    parser.add_argument(
        "-q",
        "--min_qscore",
        type=int,
        default=10,
        help="Base Min Query Quality(default=10)",
    )
    parser.add_argument(
        "--min_coverage",
        type=int,
        default=8,
        help="最小总覆盖度(default=8)",
    )
    args = parser.parse_args(args)

    output_path = (
        f"{args.outdirpre}_polyAlen_haplotype_{args.chrom}_{args.strand}_tmp.csv"
    )

    base_minQ = args.min_qscore - 1 if args.min_qscore != 0 else 0

    # csv2dict
    read_len = pd.read_csv(args.polya_csv)
    read_len_dict = read_len.set_index("read_id")["polyA_length"].to_dict() # readid:length
    # txt2dict
    snp_info = pd.read_csv(
        args.snp_info, sep="\t", usecols=["CHR", "SNP", "POS", "A1", "A2", "MAF"]
    )
    snp_info = snp_info[snp_info["CHR"] == args.chrom]
    snp_info["pos0"] = snp_info["POS"].astype(int) - 1
    snp_info["v"] = (
        snp_info["SNP"]
        + ";"
        + snp_info["A1"]
        + ";"
        + snp_info["A2"]
        + ";"
        + snp_info["MAF"].astype(str)
    )
    snp_dict = dict(zip(snp_info["pos0"], snp_info["v"]))  # pos0: SNP;A1;A2;MAF

    geno_size_df = pd.read_csv(
        args.geno_size, sep="\t", header=None, names=["chrom", "size"]
    )
    geno_chrom_end = int(
        geno_size_df[geno_size_df["chrom"] == args.chrom]["size"].values[0]
    )


    haplotype_df = pd.DataFrame(
        columns=[
            "chrom",
            "strand",
            "snp_pos_1base",
            "SNP",
            "A1",
            "A2",
            "MAF",
            "A1_len",
            "A2_len",
        ]
    )

    haplotype_df = pd.concat(
        [
            haplotype_df,
            count_haplotype(
                args.chrom,
                geno_chrom_end,
                args.strand,
                args.bam,
                read_len_dict,
                snp_dict,
                base_minQ,
            ),
        ],
        ignore_index=True,
    )
    if len(haplotype_df) != 0:
        df = haplotype_df.sort_values(by=["chrom", "snp_pos_1base"])
        df = process_all_plqtl_data(
            df,
            min_coverage=args.min_coverage,
        )
        if df is None:
            print(
                f"{args.chrom} {args.strand}中的SNP没有足够的read覆盖度，无法进行统计"
            )
            exit()
        df = df.reset_index(drop=True)
        # df = df.drop(columns=["A1_len", "A2_len"], errors="ignore")
        df.to_csv(output_path, index=None)
        print(f"{output_path}已保存")

if __name__ == "__main__":
    main()