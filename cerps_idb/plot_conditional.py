"""Plot the three conditional-recovery profiles from conditional_recovery.json."""
import json, os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
d = json.load(open(os.path.join(HERE, "conditional_recovery.json")))

fig, axes = plt.subplots(1, 3, figsize=(15, 4.2))

# ---- Exp 1: conditional closure (truth beta0) ----
e1 = d["exp1_conditional_closure"]["truth"]
g = np.array(e1["m0_grid"]); dd = np.array(e1["d"])
axes[0].plot(g, dd, "o-", color="#1f77b4", ms=4)
axes[0].axvline(60, color="k", ls="--", lw=1, label="truth m0=60")
lo, hi = e1["ci95"]
axes[0].axvspan(lo, hi, color="#1f77b4", alpha=0.15, label="95% CI")
axes[0].set_title("Exp1: conditional closure\n(beta0 pinned=truth, n_mc=16)\nm0_hat=%.2f CI[%.2f,%.2f]" % (e1["m0_hat"], lo, hi))
axes[0].set_xlabel("m0 (beta0, n_hill pinned)"); axes[0].set_ylabel("d(m0) = ||y_pred-y_obs||^2")
axes[0].set_yscale("log"); axes[0].legend(fontsize=7)

# ---- Exp 2: contamination (wrong beta0, the +50% failure case) ----
e2 = d["exp2_contamination"]["wrong_p05"]
g = np.array(e2["m0_grid"]); dd = np.array(e2["d"])
axes[1].plot(g, dd, "o-", color="#d62728", ms=4)
axes[1].axvline(60, color="k", ls="--", lw=1, label="truth m0=60")
lo, hi = e2["ci95"]
axes[1].axvspan(lo, hi, color="#d62728", alpha=0.15, label="95% CI (excludes 60)")
axes[1].set_title("Exp2: contamination\n(beta0 pinned WRONG=0.06, +50pct)\nm0_hat=%.2f CI[%.2f,%.2f] FAILS" % (e2["m0_hat"], lo, hi))
axes[1].set_xlabel("m0 (beta0 mis-pinned)"); axes[1].set_ylabel("d(m0)")
axes[1].set_yscale("log"); axes[1].legend(fontsize=7)

# ---- Exp 3: operating point m0=12 ----
e3 = d["exp3_operating_point_12"]
g = np.array(e3["m0_grid"]); dd = np.array(e3["d"])
axes[2].plot(g, dd, "o-", color="#2ca02c", ms=4)
axes[2].axvline(12, color="k", ls="--", lw=1, label="truth m0=12")
lo, hi = e3["ci95"]
axes[2].axvspan(lo, hi, color="#2ca02c", alpha=0.15, label="95% CI")
axes[2].set_title("Exp3: operating-point shift\n(m0_obs=12, n_mc=8)\nm0_hat=%.2f CI[%.2f,%.2f]" % (e3["m0_hat"], lo, hi))
axes[2].set_xlabel("m0 (beta0 pinned=truth)"); axes[2].set_ylabel("d(m0)")
axes[2].set_yscale("log"); axes[2].legend(fontsize=7)

fig.suptitle("Conditional (profile-likelihood) recovery of m0 from the inheritance block\n"
             "O_min closes numerically under conditional estimation (pin beta0 first)", fontsize=11)
fig.tight_layout(rect=[0, 0, 1, 0.95])
out = os.path.join(HERE, "conditional_recovery_profile.png")
fig.savefig(out, dpi=130)
print("saved", out)
