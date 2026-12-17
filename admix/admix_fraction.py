import numpy as np
import scipy.optimize as optimize
from raw_data_processing import read_raw_data, read_model
import admix_models


# genotype matches
def genotype_matches(genome_data, snp, major_alleles, minor_alleles):
    g_major1 = [(genome_data.get(snp[i], '-')[0] == a)
                for (i, a) in enumerate(major_alleles)]
    g_major2 = [(genome_data.get(snp[i], '-')[-1] == a)
                for (i, a) in enumerate(major_alleles)]
    g_major = np.array(g_major1).astype(int) + np.array(g_major2).astype(int)

    g_minor1 = [(genome_data.get(snp[i], '-')[0] == a)
                for (i, a) in enumerate(minor_alleles)]
    g_minor2 = [(genome_data.get(snp[i], '-')[-1] == a)
                for (i, a) in enumerate(minor_alleles)]
    g_minor = np.array(g_minor1).astype(int) + np.array(g_minor2).astype(int)

    # 计算匹配的SNP数量
    matched_count = sum(1 for i, s in enumerate(snp) if s in genome_data)
    total_snps = len(snp)

    return g_major, g_minor, matched_count, total_snps


# numerical guard against log(0) -> -inf / nan at the boundaries
_EPS = 1e-12


# log likelihood function
def likelihood(g_major, g_minor, frequency, admixture_fraction):
    # p = 每个SNP上 major 等位基因在混血群体中的频率
    # 裁剪到 (_EPS, 1-_EPS) 避免边界 log(0)；这是原实现的数学缺陷之一：
    # 某成分被顶到 1 时 p 可能出现 0，log(0)=-inf 使似然无定义、优化退化。
    p = np.clip(np.dot(frequency, admixture_fraction), _EPS, 1.0 - _EPS)
    q = 1.0 - p
    l1 = np.dot(g_major, np.log(p))
    l2 = np.dot(g_minor, np.log(q))
    # add minus sign so we can minimize the function instead of maximize
    return -(l1 + l2)


# obtain admixture fraction by applying the maximum likelihood estimation
def admix_fraction(model, raw_data_format, raw_data_file=None, tolerance=1e-3):
    genome_data = read_raw_data(raw_data_format, raw_data_file)
    snp, minor_alleles, major_alleles, frequency = read_model(model)
    g_major, g_minor, matched_count, total_snps = genotype_matches(genome_data, snp, major_alleles,
                                        minor_alleles)

    n_pop = admix_models.n_populations(model)

    # constraints of admixture fractions
    bounds = tuple((0, 1) for i in range(n_pop))
    constraints = ({'type': 'eq', 'fun': lambda af: np.sum(af) - 1})

    # MLE —— 多起点 + 多局部最优时取「最均匀」的解
    # 背景：似然曲面存在多个局部最优(稀疏覆盖的模型尤其明显)，SLSQP 落点对
    # BLAS 线程数/浮点求和顺序敏感，同一批样本会出现 74.37/41.70 这类分叉；
    # 而似然更高的往往是「把某一成分顶到 80~100%」的尖峰退化解。实践约定
    # (lyz/theytree)：稀疏覆盖下这种尖峰不算更优，**分布更均匀(熵更大)的解**
    # 才是应采用的解。因此：
    #   (1) 收紧 ftol（<=1e-6）让优化真正收敛；
    #   (2) 固定 seed 多起点(均匀 + 12 个 dirichlet(0.5) + 12 个 dirichlet(1)) 求解，
    #       收集不同局部最优（起点太少会漏掉「均匀解」的盆地，实测 K47 有的样本
    #       25 起点里只有 4 个落到均匀解）；
    #   (3) 在收敛且去重后的局部最优中，取香农熵最大(最均匀)的那个 —— 不按
    #       似然最大选（似然最大会倾向尖峰退化解）；
    #   (4) 无收敛解时退回到均匀分布。
    # 注意：只改数值求解与选解规则，模型/频率数据与概率模型本身不变。
    likelihood_func = lambda af: likelihood(g_major, g_minor, frequency, af)
    ftol = min(abs(float(tolerance)), 1e-6)

    def _solve(x0):
        return optimize.minimize(
            likelihood_func, x0, bounds=bounds, constraints=constraints,
            method='SLSQP', options={'maxiter': 800, 'ftol': ftol})

    def _norm(x):
        x = np.clip(np.asarray(x, dtype=float), 0.0, 1.0)
        s = x.sum()
        return x / s if s > 0 else np.ones(n_pop) / n_pop

    def _entropy(x):
        p = x[x > 0]
        return float(-(p * np.log(p)).sum()) if p.size else 0.0

    rng = np.random.default_rng(12345)
    starts = [np.ones(n_pop) / n_pop]
    starts += [rng.dirichlet(np.ones(n_pop) * 0.5) for _ in range(12)]
    starts += [rng.dirichlet(np.ones(n_pop)) for _ in range(12)]

    candidates = []
    for x0 in starts:
        try:
            r = _solve(x0)
        except Exception:
            continue
        if r is None or not np.isfinite(r.fun):
            continue
        candidates.append((_norm(r.x), bool(r.success)))

    good = [c for c in candidates if c[1]] or candidates
    if good:
        # 去重（同一局部最优的数值抖动）
        uniq = []
        for x, _ok in good:
            if all(np.abs(x - u).max() > 1e-4 for u in uniq):
                uniq.append(x)
        admix_frac = max(uniq, key=_entropy)
    else:
        admix_frac = np.ones(n_pop) / n_pop

    # 计算利用率
    utilization_rate = matched_count / total_snps if total_snps > 0 else 0

    return admix_frac, utilization_rate
