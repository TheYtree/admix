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

    # MLE —— 多起点 + 选解规则（lyz/theytree 约定，2026-12）
    # 背景：似然曲面存在多个局部最优(稀疏覆盖/成分共线的模型尤其明显)，SLSQP
    # 落点对起点与 BLAS 浮点顺序敏感。纯按似然最大选，有时会落到「把某一成分
    # 顶到 90%+、其余≈0」的尖峰退化解；纯按熵最大选，又会在弱可辨识的模型上
    # 挑走似然很差的平摊解。因此：
    #   (1) 收紧 ftol（<=1e-6）让优化真正收敛；
    #   (2) 固定 seed 多起点(均匀 + 12 个 dirichlet(0.5) + 12 个 dirichlet(1)) 求解，
    #       收集不同局部最优并去重；
    #   (3) 默认取最大似然解（nll 最小）；
    #   (4) 若最大似然解分布不合理（最大成分 >= MAX_COMP，尖峰退化解），
    #       则在去重后的局部最优中取「次优且合理」的解（所有成分 < MAX_COMP），
    #       但要求其 nll 不比最大似然解差超过 MAX_NLL_GAP_REL（相对值，默认 1%），
    #       避免为了「看起来均匀」而跳到似然差一大截的盆地去；
    #       若不存在这样的合理解，仍沿用最大似然解；
    #   (5) 无收敛解时退回到均匀分布。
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

    MAX_COMP = 0.90
    MAX_NLL_GAP_REL = 0.01

    def _reasonable(x):
        return float(np.max(x)) < MAX_COMP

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
        # 去重（同一局部最优的数值抖动），同一盆地只保留 nll 最小者
        uniq = []
        for x, _ok in good:
            f = float(likelihood_func(x))
            hit = None
            for i, (ux, _uf) in enumerate(uniq):
                if np.abs(x - ux).max() <= 1e-4:
                    hit = i
                    break
            if hit is None:
                uniq.append((x, f))
            elif f < uniq[hit][1]:
                uniq[hit] = (x, f)
        uniq.sort(key=lambda u: u[1])
        ml_x = uniq[0][0]
        ml_nll = uniq[0][1]
        if _reasonable(ml_x):
            admix_frac = ml_x
        else:
            ok_sols = [u for u in uniq
                       if _reasonable(u[0]) and u[1] <= ml_nll * (1.0 + MAX_NLL_GAP_REL)]
            admix_frac = ok_sols[0][0] if ok_sols else ml_x
    else:
        admix_frac = np.ones(n_pop) / n_pop

    # 计算利用率
    utilization_rate = matched_count / total_snps if total_snps > 0 else 0

    return admix_frac, utilization_rate
