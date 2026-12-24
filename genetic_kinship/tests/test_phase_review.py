"""Tests for genetic_kinship.phase_review (parity, oracles, invariance, validation, holdout)."""
from __future__ import annotations

from hashlib import sha256
import unittest

import numpy as np

from genetic_kinship.phase_review import (
    EMPIRICAL_COVERAGE_NOTE,
    HYPOTHESES,
    LAYOUTS,
    PhaseBreak,
    PhaseReviewConfig,
    PhasedDiploid,
    SingleAllele,
    UnphasedDiploid,
    factored_model,
    review_phase,
    study40_replay_config,
)
from genetic_kinship.phase_review.model import _lse

# Frozen reference values generated directly from Study 40
# (adna-cross-site-kinship/40_boundary_phase/model.py, commit c1caf83)
# on deterministic synthetic inputs seeded by 40400 + layout_index.
FROZEN_STUDY40_PARITY = {
    "PDS": {
        "n_states": 18,
        "site_llr_sum": -3606.7977619460326,
        "site_llr_norm": 183.7579934750424,
        "sp_lls": {
            "continuous": -46.57631280112812,
            "phase_error": -43.226817389435496,
            "genuine_boundary": -7.713937185685069,
            "combined": -6.949901291388317,
            "background_subgroup": -1.3904682042035825,
        },
        "sp_post": {
            "continuous": 2.363700655161973e-20,
            "phase_error": 6.7337943674781375e-19,
            "genuine_boundary": 0.0017836422823214327,
            "combined": 0.00382934355888202,
            "background_subgroup": 0.9943870141587965,
        },
        "sp_full_margin": -41.80747795085837,
        "sp_bin_common_head": [
            0.0054549039096205955,
            0.0014693434129414988,
            3.2228755809863545e-05,
            3.424921723443478e-06,
        ],
        "sp_bin_col0_head": [
            0.20462423223934337,
            0.08306217793461745,
            0.8780488253907616,
            0.8855608621289238,
        ],
        "fh_post": {
            "continuous": 1.6367870691492126e-20,
            "phase_error": 1.2568756619820346e-19,
            "genuine_boundary": 0.0009376000457558769,
            "combined": 0.0006146464729176456,
            "background_subgroup": 0.9984477534813264,
        },
        "fh_full_margin": -43.39806957082854,
        "fh_exp_boundaries": 0.001995931266783794,
        "fh_bin_common_head": [
            0.001077976499366263,
            0.0003089830617792873,
            1.1441167769730636e-05,
            8.790383150834789e-06,
        ],
        "fh_bin_col0_head": [
            0.37920826425906484,
            0.15536824230918403,
            0.9119184759341742,
            0.30163044132159617,
        ],
    },
    "PSS": {
        "n_states": 18,
        "site_llr_sum": -571.7007665061245,
        "site_llr_norm": 72.38886278171142,
        "sp_lls": {
            "continuous": 2.3840667662380612,
            "phase_error": 3.8398848995538186,
            "genuine_boundary": 3.2261202577071977,
            "combined": 3.255032826983136,
            "background_subgroup": 3.497197102067397,
        },
        "sp_post": {
            "continuous": 0.07667413142073215,
            "phase_error": 0.3287779224809425,
            "genuine_boundary": 0.17797051194566252,
            "combined": 0.18319120484832424,
            "background_subgroup": 0.23338622930433833,
        },
        "sp_full_margin": -0.3827987352180471,
        "sp_bin_common_head": [
            0.657392289159084,
            0.6514061036946921,
            0.6544999322697718,
            0.6517286216617717,
        ],
        "sp_bin_col0_head": [
            0.025705780296892907,
            0.01265563640038996,
            0.005419025300440989,
            0.00940636892809196,
        ],
        "fh_post": {
            "continuous": 0.10385790260354812,
            "phase_error": 0.12914224382529452,
            "genuine_boundary": 0.11575692122291957,
            "combined": 0.046173997012742156,
            "background_subgroup": 0.6050689353354957,
        },
        "fh_full_margin": -1.191447528440629,
        "fh_exp_boundaries": 0.1681938678179098,
        "fh_bin_common_head": [
            0.37614784603450485,
            0.36873433765432306,
            0.3659854060457896,
            0.35908247210248034,
        ],
        "fh_bin_col0_head": [
            0.02107111898073534,
            0.01080470710904857,
            0.004965418825521107,
            0.008118712761260152,
        ],
    },
    "PDDS": {
        "n_states": 190,
        "site_llr_sum": -52654.74096433172,
        "site_llr_norm": 723.2392278870175,
        "sp_lls": {
            "continuous": -55.835376519657075,
            "phase_error": -43.09093541218465,
            "genuine_boundary": -3.0575421817515416,
            "combined": -7.2934542092320385,
            "background_subgroup": 0.5947648008633335,
        },
        "sp_post": {
            "continuous": 3.029869932749647e-25,
            "phase_error": 1.0381603386228883e-19,
            "genuine_boundary": 0.025266565099190452,
            "combined": 0.0003655215492224482,
            "background_subgroup": 0.974367913351587,
        },
        "sp_full_margin": -43.71166360676931,
        "sp_bin_common_head": [
            0.0009257256407145221,
            0.00018052015933056162,
            3.0328789479197614e-05,
            9.496250317376079e-07,
        ],
        "sp_bin_col0_head": [
            0.0007014685550003483,
            0.02849530028731383,
            0.018818637277457643,
            0.831161876609318,
        ],
        "fh_post": {
            "continuous": 6.433706050280275e-26,
            "phase_error": 6.0436525201091226e-21,
            "genuine_boundary": 0.0013364080086217234,
            "combined": 0.0004314019785292002,
            "background_subgroup": 0.998232190012849,
        },
        "fh_full_margin": -46.555267756489414,
        "fh_exp_boundaries": 0.0017824785877844484,
        "fh_bin_common_head": [
            0.00012202223713468966,
            2.3194875983314235e-05,
            3.869723377739543e-06,
            1.004084016442555e-07,
        ],
        "fh_bin_col0_head": [
            0.0007306941998017056,
            0.010914600622257084,
            0.009982565527842026,
            0.7250693509742153,
        ],
    },
    "PPS": {
        "n_states": 20,
        "site_llr_sum": -11147.279837449234,
        "site_llr_norm": 350.51033807322483,
        "sp_lls": {
            "continuous": -74.97665178977886,
            "phase_error": -57.01437367832675,
            "genuine_boundary": -5.763713250935225,
            "combined": -6.682913338953978,
            "background_subgroup": -2.1263590331472293,
        },
        "sp_post": {
            "continuous": 2.217259160657983e-32,
            "phase_error": 1.4019570990268888e-24,
            "genuine_boundary": 0.025387137873152964,
            "combined": 0.010125353994527086,
            "background_subgroup": 0.9644875081323202,
        },
        "sp_full_margin": -54.92417302773559,
        "sp_bin_common_head": [
            0.0018414339489757554,
            7.879763249436465e-06,
            6.016852090265736e-09,
            1.028640066302122e-10,
        ],
        "sp_bin_col0_head": [
            0.0321701149753002,
            0.32121166787222666,
            0.21906751872730232,
            0.8906138846314114,
        ],
        "fh_post": {
            "continuous": 6.351042928976552e-33,
            "phase_error": 2.962582417942242e-25,
            "genuine_boundary": 0.0018214289659767866,
            "combined": 0.0012262205748440056,
            "background_subgroup": 0.9969523504591792,
        },
        "fh_full_margin": -56.478565976936906,
        "fh_exp_boundaries": 0.0031001131628770654,
        "fh_bin_common_head": [
            0.00020307894352101897,
            5.8627222320463776e-06,
            2.418648088999691e-07,
            3.5264326590744235e-06,
        ],
        "fh_bin_col0_head": [
            0.03172067562749141,
            0.8793419555054887,
            0.9120055355584789,
            0.9955671106862901,
        ],
    },
}


def _simulate_dataset(
    seed: int,
    layout: str,
    pattern_fn,
    flip_fn=None,
    *,
    chrom: int = 20,
    start_cm: float = 10.0,
    span_cm: float = 5.0,
    n_sites: int = 640,
    err: float = 0.01,
    ref_n: int = 80,
    x_lo: float = 0.001,
    x_hi: float = 0.999,
    force_p0_homozygous: bool = False,
    phase_blocks: bool = True,
):
    """Build a synthetic `review_phase` data dictionary with exact known ground truth."""
    rng = np.random.default_rng(seed)
    n = len(layout)
    x = np.linspace(x_lo, x_hi, n_sites)
    cm = start_cm + x * span_cm
    bp = (1_000_000 + np.arange(n_sites, dtype=np.int64) * 5_000)
    tv = (np.arange(n_sites) % 3) == 0
    f = rng.uniform(0.18, 0.82, size=n_sites)
    ones = np.clip(np.rint(f * ref_n).astype(np.int64), 4, ref_n - 4)
    zeros = ref_n - ones
    true_f = (ones + 0.5) / (ones + zeros + 1.0)

    founders = (rng.random((n_sites, 2 * n)) < true_f[:, None]).astype(np.int8)
    h = np.empty((n_sites, n, 2), dtype=np.int8)
    for i in range(n_sites):
        pat = pattern_fn(float(x[i]), i)
        for p_idx, pair in enumerate(pat):
            h[i, p_idx, 0] = founders[i, pair[0]]
            h[i, p_idx, 1] = founders[i, pair[1]]
            if force_p0_homozygous and p_idx == 0:
                h[i, 0, 1] = h[i, 0, 0]

    mut = h ^ (rng.random(h.shape) < err).astype(np.int8)
    if force_p0_homozygous:
        mut[:, 0, 1] = mut[:, 0, 0]

    obs = []
    people = tuple(f"{k}{j}" for j, k in enumerate(layout))
    for j, kind in enumerate(layout):
        if kind == "P":
            if flip_fn is None:
                fl = np.zeros(n_sites, dtype=bool)
            else:
                fl = np.asarray(flip_fn(x, j), dtype=bool)
            alleles = np.where(fl[:, None], mut[:, j, ::-1], mut[:, j, :]).astype(np.int8)
            blk = np.full(n_sites, f"blk_{j}", dtype=object) if phase_blocks else None
            obs.append(PhasedDiploid(alleles, phase_blocks=blk))
        elif kind == "D":
            dosage = (mut[:, j, 0] + mut[:, j, 1]).astype(np.int8)
            obs.append(UnphasedDiploid(dosage))
        else:
            coin = rng.random(n_sites) < 0.5
            al = np.where(coin, mut[:, j, 0], mut[:, j, 1]).astype(np.int8)
            obs.append(SingleAllele(al))

    data = dict(
        people=people,
        marker_stage="unspaced",
        chrom=np.full(n_sites, chrom, dtype=np.int32),
        bp=bp,
        cm=cm,
        tv=tv,
        ones=ones,
        zeros=zeros,
        observations=obs,
    )
    return data, (chrom, start_cm, start_cm + span_cm), h, founders


def _symmetrized_random_E(rng, m, B):
    """Generate random bin LLRs obeying exact model phase-symmetry constraints."""
    E = rng.normal(0.0, 0.35, size=(B, m.n_states, m.n_phi))
    for z in range(m.n_states):
        for r in range(m.k_phased):
            if not m.asym[z, r]:
                flip = np.arange(m.n_phi) ^ (1 << r)
                E[:, z, :] = 0.5 * (E[:, z, :] + E[:, z, :][:, flip])
    return E


def _brute_force_fhmm_oracle(m, E, span_cm, rho_z, rho_phi, tau):
    """Exact matrix forward-backward oracle over all (S * n_phi) joint states."""
    L = E * float(tau)
    B = L.shape[0]
    S = m.n_states
    P = m.n_phi
    N = S * P
    dt = float(span_cm) / B
    qz = 1.0 - np.exp(-float(rho_z) * dt)
    qp = 1.0 - np.exp(-float(rho_phi) * dt)

    Tz = np.zeros((S, S), dtype=np.float64)
    for u in m.C:
        Tz[u, u] = 1.0 - qz
        Tz[u, m.N] = qz / len(m.N)
    for u in m.N:
        Tz[u, u] = 1.0 - qz
        Tz[u, m.C] += 0.5 * qz / len(m.C)
        Tz[u, m.N] += 0.5 * qz / len(m.N)

    Tp = np.array([[1.0 - qp, qp], [qp, 1.0 - qp]], dtype=np.float64)
    if m.k_phased == 2:
        Tp = np.kron(Tp, Tp)
    T = np.kron(Tz, Tp)  # index = z * P + phi

    init_z = np.zeros(S, dtype=np.float64)
    init_z[m.C] = 0.5 / len(m.C)
    init_z[m.N] = 0.5 / len(m.N)
    init = np.kron(init_z, np.full(P, 1.0 / P, dtype=np.float64))

    # Scaled forward-backward to avoid underflow on larger B.
    em = np.exp(L.reshape(B, N) - L.reshape(B, N).max(axis=1, keepdims=True))
    log_scale = L.reshape(B, N).max(axis=1)

    alpha = np.zeros((B, N), dtype=np.float64)
    c = np.zeros(B, dtype=np.float64)
    alpha[0] = init * em[0]
    c[0] = alpha[0].sum()
    alpha[0] /= c[0]
    for t in range(1, B):
        alpha[t] = (alpha[t - 1] @ T) * em[t]
        c[t] = alpha[t].sum()
        alpha[t] /= c[t]

    beta = np.ones((B, N), dtype=np.float64)
    for t in range(B - 2, -1, -1):
        beta[t] = T @ (em[t + 1] * beta[t + 1])
        beta[t] /= c[t + 1]

    gamma = (alpha * beta).reshape(B, S, P)
    bin_common = gamma[:, m.C, :].sum(axis=(1, 2))
    C0 = m.C_asym[0]
    col0_is_A = np.array([[(m.common_side[z, 0] ^ (phi & 1)) == 0 for phi in range(P)] for z in C0])
    bin_orientable = gamma[:, C0, :].sum(axis=(1, 2))
    bin_col0_cond = (gamma[:, C0, :] * col0_is_A[None, :, :]).sum(axis=(1, 2)) / bin_orientable

    # Two-slice posteriors xi[t, i, j] = P(X_t=i, X_{t+1}=j | Y).
    is_c_flat = np.repeat(m.is_common, P)
    boundary_mask = is_c_flat[:, None] != is_c_flat[None, :]
    p_b_cut = np.zeros(B - 1, dtype=np.float64)
    p_s_by_person = [np.zeros(B - 1, dtype=np.float64) for _ in range(m.k_phased)]
    p_s_any = np.zeros(B - 1, dtype=np.float64)

    switch_masks = []
    for r in range(m.k_phased):
        asym_flat = np.repeat(m.asym[:, r], P)
        phi_bit = np.tile((np.arange(P) >> r) & 1, S)
        sm = (asym_flat[:, None] & asym_flat[None, :]) & (phi_bit[:, None] != phi_bit[None, :])
        switch_masks.append(sm)
    any_switch_mask = np.logical_or.reduce(switch_masks)

    for t in range(B - 1):
        xi = (alpha[t][:, None] * T * (em[t + 1] * beta[t + 1])[None, :]) / c[t + 1]
        p_b_cut[t] = xi[boundary_mask].sum()
        for r in range(m.k_phased):
            p_s_by_person[r][t] = xi[switch_masks[r]].sum()
        p_s_any[t] = xi[any_switch_mask].sum()

    log_z = float(np.sum(np.log(c) + log_scale))
    return dict(
        log_z=log_z,
        bin_common=bin_common,
        bin_orientable=bin_orientable,
        bin_col0_cond=bin_col0_cond,
        p_b_cut=p_b_cut,
        p_s_by_person=p_s_by_person,
        p_s_any=p_s_any,
    )


class TestStudy40Parity(unittest.TestCase):
    def test_frozen_study40_parity_all_layouts(self):
        for idx, layout in enumerate(LAYOUTS):
            with self.subTest(layout=layout):
                expected = FROZEN_STUDY40_PARITY[layout]
                m = factored_model(layout, error=0.01)
                self.assertEqual(m.n_states, expected["n_states"])

                rng = np.random.default_rng(40400 + idx)
                n_sites, B, span = 120, 16, 5.0
                f = rng.uniform(0.10, 0.90, size=n_sites)
                x = np.linspace(0.002, 0.998, n_sites)
                tv = (np.arange(n_sites) % 3) == 0
                sizes = [{"P": 4, "D": 3, "S": 2}[k] for k in layout]
                y = np.column_stack([rng.integers(0, sz, size=n_sites, dtype=np.int8) for sz in sizes])

                _, elig, E, _ = m.evidence(y, f, tv, x, B)
                self.assertTrue(elig)
                self.assertAlmostEqual(float(E.sum()), expected["site_llr_sum"], delta=1e-12)
                self.assertAlmostEqual(float(np.linalg.norm(E)), expected["site_llr_norm"], delta=1e-12)

                E_all = E[0] + E[1]
                sp = m.sumprod(E_all, span, tau=0.6, need_per_bin=True, min_orientable=1e-15)
                for k in HYPOTHESES:
                    self.assertAlmostEqual(sp["lls"][k], expected["sp_lls"][k], delta=1e-10)
                    self.assertAlmostEqual(sp["post"][k], expected["sp_post"][k], delta=1e-10)
                self.assertAlmostEqual(sp["full_margin"], expected["sp_full_margin"], delta=1e-10)
                np.testing.assert_allclose(sp["bin_common"][:4], expected["sp_bin_common_head"], atol=1e-10)
                np.testing.assert_allclose(sp["bin_col0_conditional"][:4], expected["sp_bin_col0_head"], atol=1e-10)

                fh = m.fhmm(E_all, span, rho_z=0.05, rho_phi=0.06, tau=0.6, min_orientable=1e-15)
                for k in HYPOTHESES:
                    self.assertAlmostEqual(fh["post"][k], expected["fh_post"][k], delta=1e-10)
                self.assertAlmostEqual(fh["full_margin"], expected["fh_full_margin"], delta=1e-10)
                self.assertAlmostEqual(fh["exp_boundaries"], expected["fh_exp_boundaries"], delta=1e-10)
                np.testing.assert_allclose(fh["bin_common"][:4], expected["fh_bin_common_head"], atol=1e-10)
                np.testing.assert_allclose(fh["bin_col0_conditional"][:4], expected["fh_bin_col0_head"], atol=1e-10)

    def test_profiles_and_bounded_cache(self):
        default_cfg = PhaseReviewConfig()
        self.assertFalse(default_cfg.calibrated)
        self.assertIsNone(default_cfg.thinning_cm)
        self.assertEqual(default_cfg.tau, 1.0)
        self.assertEqual(default_cfg.profile_name, "default_uncalibrated")

        for layout, exp_tau, exp_rho in (("PDS", 0.5, 0.04), ("PSS", 0.6, 0.08), ("PDDS", 0.5, 0.04), ("PPS", 0.5, 0.04)):
            rc = study40_replay_config(layout, mode="challenge")
            self.assertTrue(rc.calibrated)
            self.assertEqual(rc.tau, exp_tau)
            self.assertEqual(rc.rho_z, exp_rho)
            self.assertEqual(rc.rho_phi, exp_rho)
            self.assertEqual(rc.theta_conf, 0.55)
            self.assertEqual(rc.theta_tv, 0.05)
            self.assertEqual(rc.thinning_cm, 0.01)
            self.assertIsNone(rc.hash_buckets)
            self.assertFalse(rc.thin_before_joint)

            rs = study40_replay_config(layout, mode="simulation")
            self.assertEqual(rs.hash_buckets, (3, 4))
            self.assertTrue(rs.thin_before_joint)
            self.assertEqual(rs.span_mode, "window")

        self.assertEqual(factored_model.cache_info().maxsize, 16)
        for bad_err in (0.0, -0.01, 0.5, 0.75, float("nan"), float("inf"), True):
            with self.assertRaises(ValueError):
                factored_model("PDS", error=bad_err)


class TestBruteForceOracles(unittest.TestCase):
    def test_sumprod_matches_explicit_enumeration(self):
        rng = np.random.default_rng(7101)
        for layout in LAYOUTS:
            m = factored_model(layout, error=0.01)
            for B in (6, 8, 12):
                with self.subTest(layout=layout, B=B):
                    E = _symmetrized_random_E(rng, m, B)
                    sp = m.sumprod(E, span_cm=5.0, tau=0.6, need_per_bin=True, min_orientable=1e-15)
                    ll_enum, _ = m.enum_combined(E, tau=0.6)
                    self.assertAlmostEqual(sp["lls"]["combined"], ll_enum, delta=1e-10)
                    self.assertAlmostEqual(sum(sp["post"].values()), 1.0, delta=1e-12)
                    self.assertAlmostEqual(sum(sp["ord_comb"].values()), 1.0, delta=1e-10)
                    self.assertTrue(np.all(sp["bin_orientable"] <= sp["bin_common"] + 1e-10))

                    # Verify exact b-marginal vs s-marginal and nonshared state sum consistency
                    prefix, suffix, _ = m._prefixes(E * 0.6)
                    lb_L, ls_L, ord_L, _, zN_L = m._combined_dir_sumprod(
                        prefix, suffix, m.C, m.N, m.C_asym, m.N_asym, track_nonshared_side="right"
                    )
                    lb_R, ls_R, ord_R, _, zN_R = m._combined_dir_sumprod(
                        prefix, suffix, m.N, m.C, m.N_asym, m.C_asym, track_nonshared_side="left"
                    )
                    self.assertAlmostEqual(float(_lse(lb_L)), float(_lse(ls_L)), delta=1e-10)
                    self.assertAlmostEqual(float(_lse(lb_L)), float(_lse(zN_L)), delta=1e-10)
                    self.assertAlmostEqual(float(_lse(lb_R)), float(_lse(ls_R)), delta=1e-10)
                    self.assertAlmostEqual(float(_lse(lb_R)), float(_lse(zN_R)), delta=1e-10)

    def test_sumprod_per_bin_orientation_matches_bruteforce_m3(self):
        """Independently enumerate all M0..M4 hypotheses and verify bin_common/orientable/col0."""
        rng = np.random.default_rng(7103)
        for layout in ("PDS", "PPS"):
            with self.subTest(layout=layout):
                m = factored_model(layout, error=0.01)
                B = 6
                K = B - 1
                E = _symmetrized_random_E(rng, m, B)
                tau = 0.6
                L = E * tau
                sp = m.sumprod(E, span_cm=3.0, tau=tau, need_per_bin=True, min_orientable=1e-15)

                # Brute-force accumulate posterior per-bin common, orientable, and col0==A mass
                # across all 5 hypotheses using exact weights from sp["post"].
                post = sp["post"]
                common_bf = np.zeros(B, dtype=np.float64)
                orient_bf = np.zeros(B, dtype=np.float64)
                col0_num_bf = np.zeros(B, dtype=np.float64)

                def _add_path(weight, z_seq, phi_seq):
                    for t in range(B):
                        z = z_seq[t]
                        phi = phi_seq[t]
                        if m.is_common[z]:
                            common_bf[t] += weight
                            if m.asym[z, 0]:
                                orient_bf[t] += weight
                                if (m.common_side[z, 0] ^ (phi & 1)) == 0:
                                    col0_num_bf[t] += weight

                # M0: continuous
                m0_terms = []
                for z in m.C:
                    for phi in range(m.n_phi):
                        m0_terms.append((float(L[:, z, phi].sum()), [z] * B, [phi] * B))
                lz0 = float(_lse([x[0] for x in m0_terms]))
                for sc, zs, ps in m0_terms:
                    _add_path(post["continuous"] * np.exp(sc - lz0), zs, ps)

                # M1: phase_error
                m1_terms = []
                for r in range(m.k_phased):
                    for z in m.C_asym[r]:
                        for phi in range(m.n_phi):
                            phi2 = phi ^ (1 << r)
                            for s in range(1, B):
                                sc = float(L[:s, z, phi].sum() + L[s:, z, phi2].sum())
                                m1_terms.append((sc, [z] * B, [phi] * s + [phi2] * (B - s)))
                lz1 = float(_lse([x[0] for x in m1_terms]))
                for sc, zs, ps in m1_terms:
                    _add_path(post["phase_error"] * np.exp(sc - lz1), zs, ps)

                # M2: genuine_boundary
                m2_terms = []
                for zL_set, zR_set in ((m.C, m.N), (m.N, m.C)):
                    for zL in zL_set:
                        for zR in zR_set:
                            for phi in range(m.n_phi):
                                for b in range(1, B):
                                    sc = float(L[:b, zL, phi].sum() + L[b:, zR, phi].sum())
                                    m2_terms.append((sc, [zL] * b + [zR] * (B - b), [phi] * B))
                lz2 = float(_lse([x[0] for x in m2_terms]))
                for sc, zs, ps in m2_terms:
                    _add_path(post["genuine_boundary"] * np.exp(sc - lz2), zs, ps)

                # M3: combined
                m3_terms = []
                for zL_set, zR_set, zLa_l, zRa_l in (
                    (m.C, m.N, m.C_asym, m.N_asym),
                    (m.N, m.C, m.N_asym, m.C_asym),
                ):
                    for r in range(m.k_phased):
                        for b in range(1, B):
                            for s in range(1, B):
                                if s < b:
                                    zLs, zRs = zLa_l[r], zR_set
                                elif s == b:
                                    zLs, zRs = zLa_l[r], zRa_l[r]
                                else:
                                    zLs, zRs = zL_set, zRa_l[r]
                                for zL in zLs:
                                    for zR in zRs:
                                        zs = [zL] * b + [zR] * (B - b)
                                        for phi in range(m.n_phi):
                                            phi2 = phi ^ (1 << r)
                                            ps = [phi] * s + [phi2] * (B - s)
                                            sc = sum(float(L[t, zs[t], ps[t]]) for t in range(B))
                                            m3_terms.append((sc, zs, ps))
                lz3 = float(_lse([x[0] for x in m3_terms]))
                for sc, zs, ps in m3_terms:
                    _add_path(post["combined"] * np.exp(sc - lz3), zs, ps)

                col0_bf = col0_num_bf / orient_bf
                np.testing.assert_allclose(sp["bin_common"], common_bf, atol=1e-10)
                np.testing.assert_allclose(sp["bin_orientable"], orient_bf, atol=1e-10)
                np.testing.assert_allclose(sp["bin_col0_conditional"], col0_bf, atol=1e-10)

    def test_fhmm_matches_full_transition_matrix_oracle(self):
        rng = np.random.default_rng(7102)
        cases = [("PDS", 6), ("PDS", 8), ("PSS", 6), ("PPS", 6), ("PPS", 8), ("PDDS", 6)]
        for layout, B in cases:
            with self.subTest(layout=layout, B=B):
                m = factored_model(layout, error=0.01)
                E = _symmetrized_random_E(rng, m, B)
                span_cm, rho_z, rho_phi, tau = 4.0, 0.12, 0.15, 0.7
                fh = m.fhmm(E, span_cm=span_cm, rho_z=rho_z, rho_phi=rho_phi, tau=tau, min_orientable=1e-15)
                oracle = _brute_force_fhmm_oracle(m, E, span_cm, rho_z, rho_phi, tau)

                np.testing.assert_allclose(fh["bin_common"], oracle["bin_common"], atol=1e-10)
                np.testing.assert_allclose(fh["bin_orientable"], oracle["bin_orientable"], atol=1e-10)
                np.testing.assert_allclose(fh["bin_col0_conditional"], oracle["bin_col0_cond"], atol=1e-10)
                np.testing.assert_allclose(fh["p_b_cut"], oracle["p_b_cut"], atol=1e-10)
                self.assertAlmostEqual(fh["exp_boundaries"], float(oracle["p_b_cut"].sum()), delta=1e-10)
                for r in range(m.k_phased):
                    np.testing.assert_allclose(fh["p_s_cut_by_person"][r], oracle["p_s_by_person"][r], atol=1e-10)
                    self.assertAlmostEqual(
                        fh["exp_switches_by_person"][r], float(oracle["p_s_by_person"][r].sum()), delta=1e-10
                    )
                np.testing.assert_allclose(fh["p_s_cut_any"], oracle["p_s_any"], atol=1e-10)
                self.assertAlmostEqual(
                    fh["exp_switches_total"],
                    sum(float(v.sum()) for v in oracle["p_s_by_person"]),
                    delta=1e-10,
                )


class TestPhaseInvarianceAndPPS(unittest.TestCase):
    def test_global_phase_swap_invariance_p0_and_p1(self):
        common = ((0, 1), (0, 2), (0, 3))
        data, win, _, _ = _simulate_dataset(
            7201, "PPS", lambda x, i: common, lambda x, j: x >= 0.45 if j == 0 else np.zeros_like(x, bool)
        )
        cfg = PhaseReviewConfig(run_sensitivity=False)
        res = review_phase(data, "PPS", win, config=cfg)
        self.assertEqual(res.event_label, "phase_error")

        # Swap P0 globally: posteriors invariant, P0 bin_col0 complements (1 - p).
        obs_swap_p0 = [
            PhasedDiploid(data["observations"][0].alleles[:, ::-1], phase_blocks=data["observations"][0].phase_blocks),
            data["observations"][1],
            data["observations"][2],
        ]
        res_p0 = review_phase({**data, "observations": obs_swap_p0}, "PPS", win, config=cfg)
        for k in HYPOTHESES:
            self.assertAlmostEqual(res.sumprod_pooled.post[k], res_p0.sumprod_pooled.post[k], delta=1e-10)
            self.assertAlmostEqual(res.fhmm_pooled.post[k], res_p0.fhmm_pooled.post[k], delta=1e-10)
        np.testing.assert_allclose(res.orientation_sumprod.bin_common, res_p0.orientation_sumprod.bin_common, atol=1e-10)
        np.testing.assert_allclose(res.orientation_sumprod.bin_orientable, res_p0.orientation_sumprod.bin_orientable, atol=1e-10)
        np.testing.assert_allclose(res.orientation_sumprod.bin_col0, 1.0 - res_p0.orientation_sumprod.bin_col0, atol=1e-10)
        np.testing.assert_allclose(res.orientation_fhmm.bin_col0, 1.0 - res_p0.orientation_fhmm.bin_col0, atol=1e-10)

        # Swap P1 globally: posteriors AND P0 bin_col0 stay completely unchanged!
        obs_swap_p1 = [
            data["observations"][0],
            PhasedDiploid(data["observations"][1].alleles[:, ::-1], phase_blocks=data["observations"][1].phase_blocks),
            data["observations"][2],
        ]
        res_p1 = review_phase({**data, "observations": obs_swap_p1}, "PPS", win, config=cfg)
        for k in HYPOTHESES:
            self.assertAlmostEqual(res.sumprod_pooled.post[k], res_p1.sumprod_pooled.post[k], delta=1e-10)
            self.assertAlmostEqual(res.fhmm_pooled.post[k], res_p1.fhmm_pooled.post[k], delta=1e-10)
        np.testing.assert_allclose(res.orientation_sumprod.bin_col0, res_p1.orientation_sumprod.bin_col0, atol=1e-10)
        np.testing.assert_allclose(res.orientation_fhmm.bin_col0, res_p1.orientation_fhmm.bin_col0, atol=1e-10)

    def test_pps_p1_only_switch_and_both_phased_switches(self):
        common = ((0, 1), (0, 2), (0, 3))
        cfg = PhaseReviewConfig(run_sensitivity=False)

        # Switch ONLY in P1 at x = 0.50 (12.5 cM in [10, 15))
        data1, win1, _, _ = _simulate_dataset(
            7202, "PPS", lambda x, i: common, lambda x, j: (x >= 0.50) if j == 1 else np.zeros_like(x, bool)
        )
        r1 = review_phase(data1, "PPS", win1, config=cfg)
        self.assertEqual(r1.event_label, "phase_error")
        self.assertLess(r1.fhmm_pooled.exp_switches_by_person["P0"], 0.25)
        self.assertGreater(r1.fhmm_pooled.exp_switches_by_person["P1"], 0.80)
        self.assertGreater(r1.fhmm_pooled.exp_switches_total, 0.80)
        self.assertLess(abs(r1.fhmm_pooled.switch_locations_by_person["P1"].map_cm - 12.5), 0.40)

        # Separate switches in BOTH P0 (11.5 cM) and P1 (13.5 cM)
        data2, win2, _, _ = _simulate_dataset(
            7203,
            "PPS",
            lambda x, i: common,
            lambda x, j: (x >= 0.30) if j == 0 else (x >= 0.70),
        )
        r2 = review_phase(data2, "PPS", win2, config=cfg)
        self.assertGreater(r2.fhmm_pooled.exp_switches_by_person["P0"], 0.80)
        self.assertGreater(r2.fhmm_pooled.exp_switches_by_person["P1"], 0.80)
        self.assertGreater(r2.fhmm_pooled.exp_switches_total, 1.60)
        self.assertIn("multi_switch_mimic", r2.flags)

    def test_two_switches_in_single_phased_person_flagged(self):
        common = ((0, 1), (0, 2), (0, 3))
        data, win, _, _ = _simulate_dataset(
            7204,
            "PDS",
            lambda x, i: common,
            lambda x, j: ((x >= 0.30) & (x < 0.70)) if j == 0 else np.zeros_like(x, bool),
        )
        res = review_phase(data, "PDS", win, config=PhaseReviewConfig(run_sensitivity=False))
        self.assertGreater(res.fhmm_pooled.exp_switches_p0, 1.50)
        self.assertGreater(res.fhmm_pooled.exp_switches_total, 1.50)
        self.assertIn("multi_switch_mimic", res.flags)


class TestValidationAndSafety(unittest.TestCase):
    def _base_valid_data(self, layout="PDS", n_sites=60):
        common = ((0, 1), (0, 2), (0, 3)) if len(layout) == 3 else ((0, 1), (0, 2), (0, 3), (0, 4))
        return _simulate_dataset(7300, layout, lambda x, i: common, n_sites=n_sites)

    def test_rejects_legacy_codes_untyped_and_malformed_inputs(self):
        data, win, _, _ = self._base_valid_data("PDS", 60)

        # Legacy single-allele missing code 2 must be rejected.
        bad_s = data["observations"][2].allele.copy()
        bad_s[5] = 2
        with self.assertRaisesRegex(ValueError, "legacy missing code 2"):
            review_phase({**data, "observations": [data["observations"][0], data["observations"][1], SingleAllele(bad_s)]}, "PDS", win)

        # Half-missing PhasedDiploid must be rejected.
        bad_p = data["observations"][0].alleles.copy()
        bad_p[3] = [0, -1]
        with self.assertRaisesRegex(ValueError, "half-missing"):
            review_phase({**data, "observations": [PhasedDiploid(bad_p), data["observations"][1], data["observations"][2]]}, "PDS", win)

        # Untyped raw arrays and mismatched wrappers must be rejected.
        with self.assertRaises(ValueError):
            review_phase({**data, "observations": [data["observations"][0].alleles, data["observations"][1], data["observations"][2]]}, "PDS", win)
        with self.assertRaises(ValueError):
            review_phase({**data, "observations": [data["observations"][0], data["observations"][2], data["observations"][1]]}, "PDS", win)
        with self.assertRaises(ValueError):
            review_phase({**data, "observations": [PhasedDiploid(data["observations"][0].alleles.astype(float)), data["observations"][1], data["observations"][2]]}, "PDS", win)
        with self.assertRaises(ValueError):
            review_phase({**data, "observations": [data["observations"][0], UnphasedDiploid(data["observations"][1].dosage.astype(bool)), data["observations"][2]]}, "PDS", win)

        # Layout, stage, duplicate IDs, bad ref counts, unordered coordinates.
        with self.assertRaises(ValueError):
            review_phase(data, "DDS", win)
        with self.assertRaises(ValueError):
            review_phase({**data, "marker_stage": "spaced"}, "PDS", win)
        with self.assertRaises(ValueError):
            review_phase({**data, "people": ("A", "A", "C")}, "PDS", win)
        bad_zeros = data["zeros"].copy()
        bad_ones = data["ones"].copy()
        bad_ones[0] = 0
        bad_zeros[0] = 0
        with self.assertRaises(ValueError):
            review_phase({**data, "ones": bad_ones, "zeros": bad_zeros}, "PDS", win)
        bad_bp = data["bp"].copy()
        bad_bp[10] = bad_bp[9]
        with self.assertRaises(ValueError):
            review_phase({**data, "bp": bad_bp}, "PDS", win)
        bad_cm = data["cm"].copy()
        bad_cm[10] = bad_cm[9] - 0.1
        with self.assertRaises(ValueError):
            review_phase({**data, "cm": bad_cm}, "PDS", win)
        with self.assertRaises(ValueError):
            review_phase(data, "PDS", (23, 10.0, 15.0))
        with self.assertRaises(ValueError):
            review_phase(data, "PDS", (20, 15.0, 10.0))

    def test_phase_block_continuity_checked_before_joint_filtering_on_all_phased_cols(self):
        data, win, _, _ = self._base_valid_data("PPS", 80)

        # Put a second phase block on P1 at site 20 where S2 is MISSING (-1).
        # Continuity must STILL fail because it runs BEFORE joint filtering!
        s_miss = data["observations"][2].allele.copy()
        s_miss[20] = -1
        p1_blocks = np.full(80, "blk_1", dtype=object)
        p1_blocks[20] = "blk_2"
        obs_split = [
            data["observations"][0],
            PhasedDiploid(data["observations"][1].alleles, phase_blocks=p1_blocks),
            SingleAllele(s_miss),
        ]
        with self.assertRaisesRegex(ValueError, "multiple phase blocks"):
            review_phase({**data, "observations": obs_split}, "PPS", win)

        # Missing block ID at an observed phased site must fail.
        p0_blocks_missing = np.full(80, "blk_0", dtype=object)
        p0_blocks_missing[10] = ""
        obs_empty = [
            PhasedDiploid(data["observations"][0].alleles, phase_blocks=p0_blocks_missing),
            data["observations"][1],
            data["observations"][2],
        ]
        with self.assertRaisesRegex(ValueError, "Missing or invalid phase_blocks"):
            review_phase({**data, "observations": obs_empty}, "PPS", win)

        # Interior PhaseBreak in cm or bp on P1 must fail.
        obs_brk_cm = [
            data["observations"][0],
            PhasedDiploid(data["observations"][1].alleles, phase_breaks=(PhaseBreak(20, 12.5, "cm"),)),
            data["observations"][2],
        ]
        with self.assertRaisesRegex(ValueError, "Interior phase break"):
            review_phase({**data, "observations": obs_brk_cm}, "PPS", win)

        obs_brk_bp = [
            data["observations"][0],
            PhasedDiploid(data["observations"][1].alleles, phase_breaks=(PhaseBreak(20, int(data["bp"][40]), "bp"),)),
            data["observations"][2],
        ]
        with self.assertRaisesRegex(ValueError, "Interior phase break"):
            review_phase({**data, "observations": obs_brk_bp}, "PPS", win)

        # Omitting phase_blocks succeeds but marks phase_blocks_verified=False + warning.
        obs_unver = [
            PhasedDiploid(data["observations"][0].alleles),
            PhasedDiploid(data["observations"][1].alleles),
            data["observations"][2],
        ]
        res = review_phase({**data, "observations": obs_unver}, "PPS", win, config=PhaseReviewConfig(run_sensitivity=False))
        self.assertFalse(res.phase_blocks_verified)
        self.assertIn("phase_blocks_unverified", res.warnings)

    def test_empty_flanks_open_intervals_and_input_immutability(self):
        common = ((0, 1), (0, 2), (0, 3))
        null_pat = ((0, 1), (2, 3), (4, 5))
        # Markers only cover [11.5, 15.0) inside window [10.0, 15.0); boundary right against left edge (11.65 cM)!
        data, win, _, _ = _simulate_dataset(
            7305,
            "PDS",
            lambda x, i: null_pat if x < 0.33 else common,
            start_cm=10.0,
            span_cm=5.0,
            x_lo=0.30,
            x_hi=0.998,
            n_sites=700,
        )
        # Snapshot raw input bytes before call
        before = {
            k: sha256(np.ascontiguousarray(data[k]).tobytes()).hexdigest()
            for k in ("chrom", "bp", "cm", "tv", "ones", "zeros")
        }
        before["p0"] = sha256(data["observations"][0].alleles.tobytes()).hexdigest()
        before["d1"] = sha256(data["observations"][1].dosage.tobytes()).hexdigest()
        before["s2"] = sha256(data["observations"][2].allele.tobytes()).hexdigest()

        res = review_phase(data, "PDS", win, config=PhaseReviewConfig(run_sensitivity=False))
        self.assertEqual(res.event_label, "genuine_boundary")
        self.assertIn("empty_left_flank", res.warnings)
        self.assertIn("open_left_interval", res.warnings)
        self.assertTrue(res.boundary_location.open_left)
        self.assertIsNone(res.boundary_location.ci_lo_cm)
        self.assertIsNotNone(res.boundary_location.raw_ci_lo_cm)
        self.assertIsNone(res.boundary_location.ci_width_cm)
        self.assertGreater(res.coverage.left_empty_flank_cm, 1.4)

        # Verify symmetric right empty flank [13.5, 15.0) triggers open_right
        data_r, win_r, _, _ = _simulate_dataset(
            7308,
            "PDS",
            lambda x, i: common if x < 0.67 else null_pat,
            start_cm=10.0,
            span_cm=5.0,
            x_lo=0.002,
            x_hi=0.699,
            n_sites=700,
        )
        res_r = review_phase(data_r, "PDS", win_r, config=PhaseReviewConfig(run_sensitivity=False))
        self.assertEqual(res_r.event_label, "genuine_boundary")
        self.assertIn("empty_right_flank", res_r.warnings)
        self.assertIn("open_right_interval", res_r.warnings)
        self.assertTrue(res_r.boundary_location.open_right)
        self.assertIsNone(res_r.boundary_location.ci_hi_cm)
        self.assertIsNotNone(res_r.boundary_location.raw_ci_hi_cm)

        # Empty left flank with continuous markers leaks boundary mass into the empty flank and warns.
        data_c, win_c, _, _ = _simulate_dataset(
            7310,
            "PDS",
            lambda x, i: common,
            start_cm=10.0,
            span_cm=5.0,
            x_lo=0.35,
            x_hi=0.998,
            n_sites=600,
        )
        res_c = review_phase(data_c, "PDS", win_c, config=PhaseReviewConfig(run_sensitivity=False))
        self.assertTrue(res_c.sumprod_pooled.boundary_bound_location.open_left)
        self.assertGreater(res_c.sumprod_pooled.boundary_bound_location.left_flank_mass, 0.50)
        self.assertIn("empty_left_flank", res_c.warnings)
        self.assertIn("empty_flank_posterior_mass", res_c.warnings)

        # Verify zero mutation of caller arrays
        for k in ("chrom", "bp", "cm", "tv", "ones", "zeros"):
            self.assertEqual(sha256(np.ascontiguousarray(data[k]).tobytes()).hexdigest(), before[k])
        self.assertEqual(sha256(data["observations"][0].alleles.tobytes()).hexdigest(), before["p0"])
        self.assertEqual(sha256(data["observations"][1].dosage.tobytes()).hexdigest(), before["d1"])
        self.assertEqual(sha256(data["observations"][2].allele.tobytes()).hexdigest(), before["s2"])

    def test_ts_tv_conflict_resolves_to_unresolved(self):
        common = ((0, 1), (0, 2), (0, 3))
        drop_s = ((0, 1), (0, 2), (4, 5))
        # Use identical allele frequencies (same seed) for both regimes, then mix ts vs tv.
        data_phase, win, _, _ = _simulate_dataset(
            7306, "PDS", lambda x, i: common, lambda x, j: (x >= 0.50) if j == 0 else np.zeros_like(x, bool), n_sites=720
        )
        data_bound, _, _, _ = _simulate_dataset(
            7306, "PDS", lambda x, i: common if x < 0.50 else drop_s, n_sites=720
        )
        tv = data_phase["tv"]
        mix_p0 = np.where(tv[:, None], data_bound["observations"][0].alleles, data_phase["observations"][0].alleles)
        mix_d1 = np.where(tv, data_bound["observations"][1].dosage, data_phase["observations"][1].dosage)
        mix_s2 = np.where(tv, data_bound["observations"][2].allele, data_phase["observations"][2].allele)
        mixed = {
            **data_phase,
            "observations": [
                PhasedDiploid(mix_p0, phase_blocks=data_phase["observations"][0].phase_blocks),
                UnphasedDiploid(mix_d1),
                SingleAllele(mix_s2),
            ],
        }
        res = review_phase(mixed, "PDS", win, config=PhaseReviewConfig(run_sensitivity=False))
        self.assertEqual(res.sumprod_ts.map_class, "phase_error")
        self.assertEqual(res.sumprod_tv.map_class, "genuine_boundary")
        self.assertEqual(res.event_label, "unresolved")
        self.assertEqual(res.event_reason, "ts_tv_disagreement")
        self.assertIsNone(res.boundary_location)
        self.assertIsNone(res.switch_location)

    def test_study40_replay_profiles_end_to_end(self):
        common = ((0, 1), (0, 2), (0, 3))
        data, win, _, _ = _simulate_dataset(7309, "PDS", lambda x, i: common, n_sites=1200)
        rc = review_phase(data, "PDS", win, config=study40_replay_config("PDS", mode="challenge", run_sensitivity=False))
        rs = review_phase(data, "PDS", win, config=study40_replay_config("PDS", mode="simulation", run_sensitivity=False))
        self.assertTrue(rc.calibrated)
        self.assertTrue(rs.calibrated)
        self.assertEqual(rc.event_label, "continuous")
        self.assertEqual(rs.event_label, "continuous")
        # Simulation mode keeps only hash buckets (3, 4) (~40% of sites) before thinning.
        self.assertLess(rs.coverage.used_total, rc.coverage.used_total)

    def test_insufficient_data_returns_clean_summary(self):
        data, win, _, _ = self._base_valid_data("PDS", 40)
        low_ones = np.full(40, 3, dtype=np.int64)
        low_zeros = np.full(40, 3, dtype=np.int64)
        res = review_phase({**data, "ones": low_ones, "zeros": low_zeros}, "PDS", win)
        self.assertEqual(res.status, "insufficient_data")
        self.assertEqual(res.event_label, "unresolved")
        self.assertEqual(res.coverage.used_total, 0)
        self.assertEqual(res.coverage.ref_filtered_in_window, 40)
        self.assertIsNone(res.sumprod_pooled)


class TestIdentifiabilityAndLocalization(unittest.TestCase):
    def test_five_event_recovery_and_separated_combined_localization(self):
        common = ((0, 1), (0, 2), (0, 3))
        drop_s = ((0, 1), (0, 2), (4, 5))
        cfg = PhaseReviewConfig(run_sensitivity=True)

        # 1. Continuous
        d0, w0, _, _ = _simulate_dataset(7401, "PDS", lambda x, i: common, n_sites=720)
        r0 = review_phase(d0, "PDS", w0, config=cfg)
        self.assertEqual(r0.event_label, "continuous")
        self.assertEqual(r0.shared_side, "both")
        self.assertTrue(r0.review_only)
        self.assertFalse(r0.calibrated)
        self.assertIsNone(r0.boundary_location)
        self.assertIsNone(r0.switch_location)
        self.assertEqual(len(r0.sensitivity), 7)  # 3 thinning + 4 error

        # 2. Separated combined: s < b (s=11.5 cM, b=13.5 cM) and b < s (b=11.5 cM, s=13.5 cM)
        for seed, s_frac, b_frac, exp_ord in ((7402, 0.30, 0.70, "s_lt_b"), (7403, 0.70, 0.30, "s_gt_b")):
            with self.subTest(exp_ord=exp_ord):
                dc, wc, _, _ = _simulate_dataset(
                    seed,
                    "PDS",
                    lambda x, i, bf=b_frac: common if x < bf else drop_s,
                    lambda x, j, sf=s_frac: (x >= sf) if j == 0 else np.zeros_like(x, bool),
                    n_sites=800,
                )
                rc = review_phase(dc, "PDS", wc, config=PhaseReviewConfig(run_sensitivity=False))
                self.assertEqual(rc.event_label, "combined")
                self.assertEqual(rc.shared_side, "left")
                self.assertEqual(rc.event_ordering, exp_ord)
                self.assertIn("germline_recombination_ambiguous", rc.flags)
                self.assertEqual(rc.boundary_location.estimate_type, "model_estimate")
                self.assertEqual(rc.boundary_location.empirical_coverage_note, EMPIRICAL_COVERAGE_NOTE)
                self.assertLess(abs(rc.boundary_location.map_cm - (10.0 + b_frac * 5.0)), 0.5)
                self.assertLess(abs(rc.switch_location.map_cm - (10.0 + s_frac * 5.0)), 0.5)

        # 3. Background subgroup
        dbg, wbg, _, _ = _simulate_dataset(
            7404,
            "PDS",
            lambda x, i: drop_s,
            lambda x, j: (x >= 0.50) if j == 0 else np.zeros_like(x, bool),
            n_sites=720,
        )
        rbg = review_phase(dbg, "PDS", wbg, config=PhaseReviewConfig(run_sensitivity=False))
        self.assertEqual(rbg.event_label, "background_subgroup")
        self.assertEqual(rbg.shared_side, "neither")

    def test_identifiability_flags_drop_p_opposite_copy_coincident_and_multi_boundary(self):
        common = ((0, 1), (0, 2), (0, 3))
        drop_p = ((4, 5), (0, 2), (0, 3))
        drop_s = ((0, 1), (0, 2), (4, 5))
        opp_s = ((0, 1), (0, 2), (1, 3))
        cfg = PhaseReviewConfig(run_sensitivity=False)

        # Theorem 1: drop_P boundary -> phased_dropout_unidentifiable
        d_dp, w_dp, _, _ = _simulate_dataset(7410, "PDS", lambda x, i: common if x < 0.50 else drop_p, n_sites=720)
        r_dp = review_phase(d_dp, "PDS", w_dp, config=cfg)
        self.assertEqual(r_dp.event_label, "genuine_boundary")
        self.assertIn("phased_dropout_unidentifiable", r_dp.flags)

        # Theorem 2: coincident opposite-copy + switch at s == b -> genuine_boundary + coincident_opposite_copy
        d_opp, w_opp, _, _ = _simulate_dataset(
            7411,
            "PDS",
            lambda x, i: common if x < 0.50 else opp_s,
            lambda x, j: (x >= 0.50) if j == 0 else np.zeros_like(x, bool),
            n_sites=720,
        )
        r_opp = review_phase(d_opp, "PDS", w_opp, config=cfg)
        self.assertEqual(r_opp.event_label, "genuine_boundary")
        self.assertIn("coincident_opposite_copy", r_opp.flags)
        self.assertIsNone(r_opp.switch_location)

        # Theorem 3: coincident drop_S at s == b -> combined with suppressed ordering
        d_coinc, w_coinc, _, _ = _simulate_dataset(
            7412,
            "PDS",
            lambda x, i: common if x < 0.50 else drop_s,
            lambda x, j: (x >= 0.50) if j == 0 else np.zeros_like(x, bool),
            n_sites=800,
        )
        r_coinc = review_phase(d_coinc, "PDS", w_coinc, config=cfg)
        self.assertEqual(r_coinc.event_label, "combined")
        self.assertEqual(r_coinc.event_ordering, "unresolved")
        self.assertIn("coincident_ordering_unidentifiable", r_coinc.flags)

        # Multi-boundary internal segment (N | C | N) -> multi_boundary_possible
        d_mb, w_mb, _, _ = _simulate_dataset(
            7413,
            "PDS",
            lambda x, i: common if (0.28 <= x < 0.72) else drop_s,
            n_sites=800,
        )
        r_mb = review_phase(d_mb, "PDS", w_mb, config=cfg)
        self.assertGreater(r_mb.fhmm_pooled.exp_boundaries, 1.40)
        self.assertIn("multi_boundary_possible", r_mb.flags)


class TestHoldoutAndAlleleSelection(unittest.TestCase):
    def test_holdout_disjointness_and_confident_selection(self):
        common = ((0, 1), (0, 2), (0, 3))
        data, win, _, founders = _simulate_dataset(7501, "PDS", lambda x, i: common, n_sites=720, err=0.005)
        p0_al = data["observations"][0].alleles
        het_idx = np.flatnonzero(p0_al[:, 0] != p0_al[:, 1])
        holdout = np.zeros(720, dtype=bool)
        chosen = het_idx[::30][:10]
        holdout[chosen] = True

        cfg = PhaseReviewConfig(run_sensitivity=True)
        res = review_phase(data, "PDS", win, config=cfg, holdout_mask=holdout)
        self.assertEqual(res.coverage.holdout_markers_in_window, len(chosen))
        self.assertEqual(res.coverage.used_total, 720 - len(chosen))
        self.assertEqual(len(res.holdout_alleles), len(chosen))
        for row in res.holdout_alleles:
            self.assertEqual(row.status, "selected")
            self.assertEqual(row.selected_col, 0)
            self.assertEqual(row.selected_allele, int(p0_al[row.site_index, 0]))
            # Because err=0.005, P0 col 0 carries founder 0 at almost every held-out site.
            self.assertIn(row.selected_allele, (0, 1))

        # Mutate partner calls at held-out sites: fit, digests, sensitivity, and holdout decisions must be identical!
        d1_mut = data["observations"][1].dosage.copy()
        s2_mut = data["observations"][2].allele.copy()
        d1_mut[holdout] = 2 - np.clip(d1_mut[holdout], 0, 2)
        s2_mut[holdout] = 1 - np.clip(s2_mut[holdout], 0, 1)
        data_mut = {
            **data,
            "observations": [data["observations"][0], UnphasedDiploid(d1_mut), SingleAllele(s2_mut)],
        }
        res_mut = review_phase(data_mut, "PDS", win, config=cfg, holdout_mask=holdout)
        self.assertEqual(res.coverage.selected_indices_sha256, res_mut.coverage.selected_indices_sha256)
        self.assertEqual(res.sumprod_pooled.lls, res_mut.sumprod_pooled.lls)
        self.assertEqual(res.sumprod_ts.lls, res_mut.sumprod_ts.lls)
        self.assertEqual(res.sumprod_tv.lls, res_mut.sumprod_tv.lls)
        self.assertEqual(res.fhmm_pooled.post, res_mut.fhmm_pooled.post)
        self.assertEqual(res.sensitivity, res_mut.sensitivity)
        self.assertEqual(res.holdout_alleles, res_mut.holdout_alleles)

    def test_holdout_abstains_on_absent_sharing_ibd2_and_homozygous_tie(self):
        cfg = PhaseReviewConfig(run_sensitivity=False)

        # 1. Absent sharing (unrelated background) -> unresolved_low_sharing & bin_col0 suppressed (NaN)
        null_pat = ((0, 1), (2, 3), (4, 5))
        d_bg, w_bg, _, _ = _simulate_dataset(7502, "PDS", lambda x, i: null_pat, n_sites=600)
        p0_bg = d_bg["observations"][0].alleles
        het_bg = np.flatnonzero(p0_bg[:, 0] != p0_bg[:, 1])[:5]
        hmask_bg = np.zeros(600, dtype=bool)
        hmask_bg[het_bg] = True
        r_bg = review_phase(d_bg, "PDS", w_bg, config=cfg, holdout_mask=hmask_bg)
        self.assertTrue(np.all(np.isnan(r_bg.orientation_sumprod.bin_col0)))
        self.assertTrue(np.all(np.isnan(r_bg.orientation_fhmm.bin_col0)))
        for row in r_bg.holdout_alleles:
            self.assertIsNone(row.selected_allele)
            self.assertEqual(row.status, "unresolved_low_sharing")

        # 2. IBD2 across all three (AB / AB / AB) -> high bin_common, ~0 bin_orientable -> unresolved_unorientable
        ibd2_pat = ((0, 1), (0, 1), (0, 1))
        d_ibd2, w_ibd2, _, _ = _simulate_dataset(7503, "PDS", lambda x, i: ibd2_pat, n_sites=720)
        p0_ibd2 = d_ibd2["observations"][0].alleles
        het_ibd2 = np.flatnonzero(p0_ibd2[:, 0] != p0_ibd2[:, 1])[:5]
        hmask_ibd2 = np.zeros(720, dtype=bool)
        hmask_ibd2[het_ibd2] = True
        r_ibd2 = review_phase(d_ibd2, "PDS", w_ibd2, config=cfg, holdout_mask=hmask_ibd2)
        self.assertGreater(float(r_ibd2.orientation_sumprod.bin_common.mean()), 0.90)
        self.assertLess(float(r_ibd2.orientation_sumprod.bin_orientable.mean()), 0.10)
        self.assertTrue(np.all(np.isnan(r_ibd2.orientation_sumprod.bin_col0)))
        for row in r_ibd2.holdout_alleles:
            self.assertIsNone(row.selected_allele)
            self.assertEqual(row.status, "unresolved_unorientable")

        # 3. Homozygous-P0 window with held-out het sites (exact 50:50 tie) -> unresolved_low_orientation_confidence
        common = ((0, 1), (0, 2), (0, 3))
        d_hom, w_hom, _, _ = _simulate_dataset(
            7504, "PDS", lambda x, i: common, n_sites=600, force_p0_homozygous=True
        )
        p0_mod = d_hom["observations"][0].alleles.copy()
        hold_idx = np.array([100, 250, 400])
        p0_mod[hold_idx, 0] = 0
        p0_mod[hold_idx, 1] = 1
        hmask_hom = np.zeros(600, dtype=bool)
        hmask_hom[hold_idx] = True
        d_hom_obs = {
            **d_hom,
            "observations": [
                PhasedDiploid(p0_mod, phase_blocks=d_hom["observations"][0].phase_blocks),
                d_hom["observations"][1],
                d_hom["observations"][2],
            ],
        }
        r_hom = review_phase(d_hom_obs, "PDS", w_hom, config=cfg, holdout_mask=hmask_hom)
        self.assertGreater(float(r_hom.orientation_sumprod.bin_common.mean()), 0.90)
        self.assertGreater(float(r_hom.orientation_sumprod.bin_orientable.mean()), 0.90)
        np.testing.assert_allclose(r_hom.orientation_sumprod.bin_col0, 0.5, atol=1e-10)
        for row in r_hom.holdout_alleles:
            self.assertIsNone(row.selected_allele)
            self.assertEqual(row.status, "unresolved_low_orientation_confidence")


if __name__ == "__main__":
    unittest.main()
