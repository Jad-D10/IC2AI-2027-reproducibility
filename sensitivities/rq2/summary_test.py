"""No simulator and no assessment inputs. Run python3 summary_test.py."""
from summary import Draws, Crossed, Tables, kernel, np, defaultdict


def check():
    f = kernel()
    rng = np.random.default_rng(52301)
    s = Draws("B",3,f,53)
    for w in (1,6):
        v = rng.integers(-9,9,(3,96,w)).astype(float)
        v[rng.random(v.shape)<.3] = np.nan
        v[1,:,:] = np.nan
        v[2,1:,:] = np.nan
        v[2,0,0] = 1.
        np.testing.assert_equal(s.estimate(v).values,Crossed.estimate(s,v).values)

    rows = defaultdict(list)
    table = Tables(s,rows,"B","PID")
    # Je ratios for R/P under P tuning 0.5 and 0.8. Under R tuning 0.25.
    x = np.ones((3,96,1,2,3,8))
    x[...,0,2,0] = .5
    x[:,48:,:,0,2,0] = .8
    x[...,1,2,0] = .25
    x[...,1,2,1] = 1.03
    x[...,1,2,2] = .93
    # One stop under R tuning removes a low P-tuned benefit from both medians.
    x[:,95,:,1,2,:7] = np.nan
    y = x.copy()
    # One infeasible R-tuned fit removes 96 attempts, never 96 stops.
    y[1,:,:,1,:,:7] = np.nan
    y[1,:,:,1,:,7] = 0
    table.analyze({(a,d):x if a=="baseline" else y
                   for a in ("baseline","screened") for d in (0,8)})
    def row(name,arm,contrast):
        return next(r for r in rows[name] if r["arm"]==arm and r["contrast"]==contrast)
    c = row("contrasts","screened","fit:R")
    assert (c["planned"],c["attempts"],c["joint"],c["new_only"])==(288,192,190,2)
    assert c["B_n"]==2 and c["VX_5"]==0 and c["V_X_cap_5"]==190
    assert c["net_wins"]==190 and c["net_losses"]==2
    np.testing.assert_allclose([c["V"],c["X"]],[3.,-7.])
    p = row("contrasts","baseline","P:R/P")
    assert np.isclose(p["B"],35)
    i = row("interactions","baseline","I_R")
    np.testing.assert_allclose([i["I"],i["P_B"],i["R_B"]],[25,50,75])
    np.testing.assert_allclose([i["rank_lower"],i["rank_upper"]],[40,40])
    assert i["complete"]==285
    j = row("interactions","screened","I_R")
    assert j["I_n"]==2 and j["complete"]==190 and j["I_undef"]>0
    assert np.isneginf(j["rank_lower"]) and np.isposinf(j["rank_upper"])
    diff = row("differences","screened","I_R:screened-baseline")
    assert diff["delta"]==0 and diff["complete"]==190
    np.testing.assert_allclose([diff["delta_lo"],diff["delta_hi"]],[0,0])
    print("Synthetic checks passed for bootstrap, common masks, missing fits, stops, and rank bounds.")


if __name__=="__main__":
    check()
