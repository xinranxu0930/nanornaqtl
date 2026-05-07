import pandas as pd
import pysam
import argparse
import numpy as np
from scipy import stats
import warnings
import ast
import numpy as np
import json
from scipy.stats import gaussian_kde
from scipy.special import betaln, gammaln

warnings.filterwarnings("ignore")


def count_haplotype(
    chrom, end, strand, bamfile, read_st_dict, snp_file_dict, base_minQ
):
    # read_st_dict read对应的稳定性指标 readid:rate
    # snp_file_dict snp位点信息 # pos0: rsid;A1;A2;MAF
    snp_bases = {}
    # snp_bases 存放的是snp位点 [pos0]:{read1:"A",read2:"A",read3:"T"}
    with pysam.AlignmentFile(bamfile, "rb") as samfile:
        for pileupcolumn in samfile.pileup(
            chrom,
            0,
            end,
            min_base_quality=base_minQ,
            stepper="samtools",
            max_depth=5000000,
        ):
            base_pos = pileupcolumn.reference_pos
            ## 处理snp位点的情况
            # 1判断位置是否是snp
            if base_pos in snp_file_dict:
                # 2判断是否是杂合子位点
                seqs = [
                    i.upper() for i in pileupcolumn.get_query_sequences()
                ]  # 被覆盖位点处的所有碱基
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
            "A1_IR",
            "A2_IR",
        ]
    )
    result = start_get_haplotypes(snp_bases, read_st_dict, snp_file_dict)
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


def start_get_haplotypes(snp_bases, read_st_dict, snp_file_dict):
    res_l = []
    # snp_bases [pos0]:{read1:"A",read2:"A",read3:"T"}
    # read_st_dict readid:rate
    for snp_pos, snp_base in snp_bases.items():
        # 筛选出snp覆盖的read有稳定性分数的read
        snp_base_filter = {
            key: value for key, value in snp_base.items() if key in read_st_dict
        }
        if len(snp_base_filter) == 0:
            continue
        res = get_haplotypes(snp_base_filter, read_st_dict, snp_file_dict[snp_pos])
        if res is not None:
            a1, a2, A1_ir, A2_ir, snpID, maf = res
            res_l.append([a1, a2, A1_ir, A2_ir, snpID, maf, snp_pos])
    if len(res_l) != 0:
        return res_l
    else:
        return None


def get_haplotypes(snp_base, read_st_dict, snp_file_dict_res):
    snpID, A1, A2, maf = snp_file_dict_res.split(";")[:4]
    maf = float(maf)
    A1_read = set(k for k, v in snp_base.items() if v == A1)
    A2_read = set(k for k, v in snp_base.items() if v == A2)
    if A1_read and A2_read:
        A1_ir = [
            read_st_dict[read_id] for read_id in A1_read if read_id in read_st_dict
        ]
        A2_ir = [
            read_st_dict[read_id] for read_id in A2_read if read_id in read_st_dict
        ]
        if len(A1_ir) == 0 or len(A2_ir) == 0:
            return None
        return A1, A2, A1_ir, A2_ir, snpID, maf
    else:
        return None

from scipy.special import betaln, gammaln


def _log_beta_binomial_marginal(n_success, n_total, alpha_prior=1.0, beta_prior=1.0):
    """
    计算Beta-Binomial模型的对数边际似然 log P(data | alpha, beta)
    
    用于零膨胀层(BF_zero)的解析计算
    """
    return (gammaln(n_total + 1) - gammaln(n_success + 1) - gammaln(n_total - n_success + 1) +
            betaln(n_success + alpha_prior, n_total - n_success + beta_prior) -
            betaln(alpha_prior, beta_prior))


def _log_beta_marginal_grid(ir_values, log_alpha_grid, log_beta_grid):
    """
    在(alpha, beta)二维网格上计算Beta分布的对数边际似然
    log P(data) = log integral P(data | alpha, beta) * P(alpha, beta) d_alpha d_beta
    
    使用弱信息先验 alpha, beta ~ Gamma(2, 0.1)，对数空间网格积分
    """
    if len(ir_values) == 0:
        return 0.0
    
    ir_clip = np.clip(ir_values, 1e-6, 1 - 1e-6)
    sum_log_x = np.sum(np.log(ir_clip))
    sum_log_1mx = np.sum(np.log(1 - ir_clip))
    n = len(ir_values)
    
    A, B = np.meshgrid(log_alpha_grid, log_beta_grid, indexing='ij')
    alphas = np.exp(A)
    betas = np.exp(B)
    
    # 对数似然: n*[lgamma(a+b)-lgamma(a)-lgamma(b)] + (a-1)*sum_log_x + (b-1)*sum_log_1mx
    log_lik = (n * (gammaln(alphas + betas) - gammaln(alphas) - gammaln(betas)) +
               (alphas - 1) * sum_log_x + (betas - 1) * sum_log_1mx)
    
    # Gamma(2, 0.1) 先验的对数密度: log(rate^shape/Gamma(shape)) + (shape-1)*log(x) - rate*x
    # shape=2, rate=0.1
    log_prior = (2 * np.log(0.1) - gammaln(2) + 1 * (A + B) - 0.1 * (alphas + betas))
    
    # 对数空间网格积分: 雅可比 = alpha*beta（因为是log空间均匀网格）
    d_log_a = log_alpha_grid[1] - log_alpha_grid[0]
    d_log_b = log_beta_grid[1] - log_beta_grid[0]
    
    log_integrand = log_lik + log_prior + A + B  # +A+B 是 d_alpha d_beta = alpha*beta * d_log_a d_log_b
    
    # log-sum-exp 数值稳定
    max_val = np.max(log_integrand)
    log_marg = max_val + np.log(np.sum(np.exp(log_integrand - max_val))) + np.log(d_log_a) + np.log(d_log_b)
    
    return log_marg


def _compute_zero_inflated_beta_bf(A1_ir, A2_ir, n_mc=5000, random_seed=42):
    """
    计算两层零膨胀Beta模型的BF和后验效应量
    
    返回: dict包含 bf_total, bf_zero, bf_intensity, beta, se
    """
    rng = np.random.default_rng(random_seed)
    
    n1, n2 = len(A1_ir), len(A2_ir)
    n1_zero = int(np.sum(A1_ir == 0))
    n2_zero = int(np.sum(A2_ir == 0))
    n1_nonzero = n1 - n1_zero
    n2_nonzero = n2 - n2_zero
    
    # ===== 第一层: 零膨胀层 BF (Beta-Binomial 解析) =====
    # H0: 两组共享同一个 pi (mature比例)
    # H1: 两组各有独立的 pi
    log_marg_h0_zero = _log_beta_binomial_marginal(
        n1_zero + n2_zero, n1 + n2, 1.0, 1.0
    )
    log_marg_h1_zero = (
        _log_beta_binomial_marginal(n1_zero, n1, 1.0, 1.0) +
        _log_beta_binomial_marginal(n2_zero, n2, 1.0, 1.0)
    )
    log_bf_zero = log_marg_h1_zero - log_marg_h0_zero
    bf_zero = np.exp(np.clip(log_bf_zero, -50, 50))
    
    # ===== 第二层: 强度层 BF (Beta 二维网格积分) =====
    # fallback: 合计非零read < 3 时,该层无证据
    A1_nz = A1_ir[A1_ir > 0]
    A2_nz = A2_ir[A2_ir > 0]
    
    if (n1_nonzero + n2_nonzero) < 3 or n1_nonzero == 0 or n2_nonzero == 0:
        bf_intensity = 1.0
        log_bf_intensity = 0.0
    else:
        # 对数空间网格: alpha, beta in [0.1, 100]
        log_alpha_grid = np.linspace(np.log(0.1), np.log(100), 50)
        log_beta_grid = np.linspace(np.log(0.1), np.log(100), 50)
        
        log_marg_h0_int = _log_beta_marginal_grid(
            np.concatenate([A1_nz, A2_nz]), log_alpha_grid, log_beta_grid
        )
        log_marg_h1_int = (
            _log_beta_marginal_grid(A1_nz, log_alpha_grid, log_beta_grid) +
            _log_beta_marginal_grid(A2_nz, log_alpha_grid, log_beta_grid)
        )
        log_bf_intensity = log_marg_h1_int - log_marg_h0_int
        bf_intensity = np.exp(np.clip(log_bf_intensity, -50, 50))
    
    # ===== 总 BF =====
    bf_total = bf_zero * bf_intensity
    bf_total = min(bf_total, 1e10)  # 数值上限,避免inf
    
    # ===== 效应量: 后验整体IR均值的logit差 (A1 - A2) =====
    # pi 后验 ~ Beta(1+n_nonzero, 1+n_zero) (注: pi=触发IR的概率,即非零比例)
    pi1_samples = rng.beta(1 + n1_nonzero, 1 + n1_zero, n_mc)
    pi2_samples = rng.beta(1 + n2_nonzero, 1 + n2_zero, n_mc)
    
    # 强度层后验: 用矩估计+拉普拉斯近似采样,样本量足够时近似为正态
    # 简化: 样本足够时直接从经验分布的Beta矩估计采样
    def _sample_beta_mean_posterior(ir_nonzero, n_samples, rng):
        if len(ir_nonzero) < 2:
            # fallback: 用先验Beta(1,1) -> mean=0.5
            return rng.uniform(0.01, 0.99, n_samples)
        m = np.mean(ir_nonzero)
        v = np.var(ir_nonzero, ddof=1)
        # 矩估计 alpha, beta
        if v >= m * (1 - m) or v <= 0:
            v = m * (1 - m) * 0.5  # 安全兜底
        common = m * (1 - m) / v - 1
        a_hat = max(m * common, 0.5)
        b_hat = max((1 - m) * common, 0.5)
        # 后验近似为 Beta(a_hat*n, b_hat*n) 的均值采样
        n = len(ir_nonzero)
        # Beta均值的后验近似: 用Beta(sum_x*scale, sum_1mx*scale)采样近似
        sum_x = np.sum(ir_nonzero)
        sum_1mx = np.sum(1 - ir_nonzero)
        return rng.beta(sum_x + a_hat, sum_1mx + b_hat, n_samples)
    
    mu1_nonzero = _sample_beta_mean_posterior(A1_nz, n_mc, rng) if n1_nonzero >= 2 else np.full(n_mc, np.mean(A1_nz) if n1_nonzero > 0 else 0.5)
    mu2_nonzero = _sample_beta_mean_posterior(A2_nz, n_mc, rng) if n2_nonzero >= 2 else np.full(n_mc, np.mean(A2_nz) if n2_nonzero > 0 else 0.5)
    
    # 整体IR均值 = pi * mu_nonzero
    mean_ir1_samples = pi1_samples * mu1_nonzero
    mean_ir2_samples = pi2_samples * mu2_nonzero
    
    # logit差作为beta
    m1_clip = np.clip(mean_ir1_samples, 1e-6, 1 - 1e-6)
    m2_clip = np.clip(mean_ir2_samples, 1e-6, 1 - 1e-6)
    logit_diff = (np.log(m1_clip / (1 - m1_clip)) -
                  np.log(m2_clip / (1 - m2_clip)))
    
    beta_est = np.mean(logit_diff)
    se_est = np.std(logit_diff, ddof=1)
    
    return {
        'bf_total': bf_total,
        'bf_zero': bf_zero,
        'bf_intensity': bf_intensity,
        'beta': beta_est,
        'se': se_est,
    }

def bayesian_irqtl_single_snp(row, mcmc_samples=5000, random_seed=42):
    """
    基于两层零膨胀Beta模型的贝叶斯irQTL分析
    
    第一层(零膨胀层): A1/A2两组中IR>0的比例是否不同 -> BF_zero
    第二层(强度层): IR>0条件下,两组的IR分布是否不同 -> BF_intensity
    总BF: BF_total = BF_zero * BF_intensity
    
    效应量: 整体IR均值的后验logit差 (A1 - A2),与m6A-QTL方向一致
    """
    # 数据解析
    try:
        A1_ir = ast.literal_eval(row['A1_IR']) if isinstance(row['A1_IR'], str) else row['A1_IR']
        A2_ir = ast.literal_eval(row['A2_IR']) if isinstance(row['A2_IR'], str) else row['A2_IR']
    except:
        A1_ir, A2_ir = row['A1_IR'], row['A2_IR']
    
    A1_ir = np.array(A1_ir, dtype=np.float64)
    A2_ir = np.array(A2_ir, dtype=np.float64)
    A1_ir = A1_ir[np.isfinite(A1_ir) & (A1_ir >= 0) & (A1_ir <= 1)]
    A2_ir = A2_ir[np.isfinite(A2_ir) & (A2_ir >= 0) & (A2_ir <= 1)]
    
    if len(A1_ir) < 2 or len(A2_ir) < 2:
        print(f"  跳过 {row.get('SNP', '?')}: A1={len(A1_ir)} reads, A2={len(A2_ir)} reads")
        return None
    
    # 贝叶斯部分: 两层零膨胀Beta BF + 后验效应量
    bayes_res = _compute_zero_inflated_beta_bf(
        A1_ir, A2_ir, n_mc=mcmc_samples, random_seed=random_seed
    )
    
    # 频率派部分: Mann-Whitney U 双尾
    try:
        _, p_mw = stats.mannwhitneyu(A1_ir, A2_ir, alternative='two-sided')
    except ValueError:
        # 两组完全相同时MW会报错,赋p=1
        p_mw = 1.0
    
    return {
        'beta': bayes_res['beta'],
        'SE': bayes_res['se'],
        'bayes_factor': bayes_res['bf_total'],
        'BF_zero': bayes_res['bf_zero'],
        'BF_intensity': bayes_res['bf_intensity'],
        'MW_pvalue': p_mw,
    }

def process_all_irqtl_data(haplotype_df, min_coverage, mcmc_samples, random_seed=42):
    """
    遍历所有SNP进行两层零膨胀Beta贝叶斯irQTL分析
    """
    print(f"开始贝叶斯irQTL分析...")
    print(f"参数: min_coverage={min_coverage}, mcmc_samples={mcmc_samples}")
    
    # ===== 1. 数据质控 =====
    print(f"\n步骤1: 数据质控...")
    
    def count_valid_ir(ir_list):
        """有效IR值: 0 <= ir <= 1 且非NaN"""
        if isinstance(ir_list, str):
            try:
                ir_list = ast.literal_eval(ir_list)
            except:
                return 0
        if not isinstance(ir_list, (list, np.ndarray)):
            return 0
        ir_arr = np.array(ir_list)
        return np.sum(np.isfinite(ir_arr) & (ir_arr >= 0) & (ir_arr <= 1))
    
    haplotype_df = haplotype_df.copy()
    haplotype_df['_n_A1'] = haplotype_df['A1_IR'].apply(count_valid_ir)
    haplotype_df['_n_A2'] = haplotype_df['A2_IR'].apply(count_valid_ir)
    haplotype_df['_total_cov'] = haplotype_df['_n_A1'] + haplotype_df['_n_A2']
    
    filtered_df = haplotype_df[haplotype_df['_total_cov'] >= min_coverage].copy()
    filtered_df = filtered_df.reset_index(drop=True)
    
    print(f"  过滤前SNP数量: {len(haplotype_df)}")
    print(f"  过滤后SNP数量: {len(filtered_df)}")
    
    if len(filtered_df) == 0:
        print("警告: 没有SNP通过质控")
        return None
    
    filtered_df = filtered_df.drop(columns=['_n_A1', '_n_A2', '_total_cov'])
    
    # ===== 2. 遍历分析 =====
    print(f"\n步骤2: 贝叶斯分析...")
    results = []
    n_success, n_fail = 0, 0
    
    for idx, row in filtered_df.iterrows():
        if (idx + 1) % 100 == 0 or idx == 0:
            print(f"  进度: {idx+1}/{len(filtered_df)}")
        
        bayes_result = bayesian_irqtl_single_snp(
            row,
            mcmc_samples=mcmc_samples,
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
                'A1_IR': row['A1_IR'],
                'A2_IR': row['A2_IR'],
            }
            result.update(bayes_result)
            results.append(result)
            n_success += 1
        else:
            n_fail += 1
    
    print(f"\n分析完成: 成功 {n_success}, 失败 {n_fail}")
    
    if len(results) == 0:
        print("错误: 所有SNP分析都失败")
        return None
    
    return pd.DataFrame(results)


def main(args=None):
    parser = argparse.ArgumentParser(
        description="Nanopore direct RNA data call irQTL(QTLs related to intron retention rate)."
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
        "--ir_csv",
        type=str,
        help="*_intronRetention_result.csv路径，由nanornaqtl pheno得到的结果",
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
    parser.add_argument(
        "--mcmc_samples",
        type=int,
        default=2000,
        help="蒙特卡洛采样数(default=2000)",
    )
    args = parser.parse_args(args)

    output_path = (
        f"{args.outdirpre}_intronretention_haplotype_{args.chrom}_{args.strand}_tmp.csv"
    )

    base_minQ = args.min_qscore - 1 if args.min_qscore != 0 else 0

    # csv2dict
    read_st = pd.read_csv(args.ir_csv, usecols=[0, 4])
    read_st_dict = read_st.set_index("readID")[
        "IntronRetentionRate"
    ].to_dict()  # readid:rate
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
            "A1_IR",
            "A2_IR",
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
                read_st_dict,
                snp_dict,
                base_minQ,
            ),
        ],
        ignore_index=True,
    )
    if len(haplotype_df) != 0:
        df = haplotype_df.sort_values(by=["chrom", "snp_pos_1base"])
        df = process_all_irqtl_data(
            df,
            min_coverage=args.min_coverage,
            mcmc_samples=args.mcmc_samples,
        )
        if df is None:
            print(
                f"{args.chrom} {args.strand}中的SNP没有足够的read覆盖度，无法进行统计"
            )
            return
        df = df.reset_index(drop=True)
        df = df.drop(columns=["A1_IR", "A2_IR"], errors="ignore")
        df.to_csv(output_path, index=None)
        print(f"{output_path}已保存")
        return df


if __name__ == "__main__":
    main()