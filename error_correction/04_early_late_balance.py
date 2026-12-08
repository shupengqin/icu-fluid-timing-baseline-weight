import os, runpy, numpy as np, statsmodels.formula.api as smf, statsmodels.api as sm
g = runpy.run_path(os.path.join(os.path.dirname(os.path.abspath(__file__)), "03_fluid_adjusted_reference.py"))
v, COV, fit = g["v"], g["COV"], g["fit"]
A = v["adm_wt_kg"]
early = 100*v["net_a_w0_ml"]/(A*1000)
late = 100*(v["net72_ml"]-v["net_a_w0_ml"])/(A*1000)
allb = 100*v["net72_ml"]/(A*1000)
for lab,x in (("balance 0-72h",allb),("balance A->W0 (early)",early),("balance W0->72h (late)",late),("weight gain W0->d3",v["X_T"])):
    print(lab, np.round(fit(v,x),3), "mean", round(x.mean(),2))
m = smf.glm(f"death ~ e + l + {COV}", v.assign(e=early/5,l=late/5), family=sm.families.Binomial()).fit()
print("joint early/late:", np.round(np.exp(m.params[["e","l"]]),3).to_dict(), np.round(np.exp(m.conf_int().loc[["e","l"]]),3).values.tolist())
m = smf.glm(f"death ~ e + t + {COV}", v.assign(e=early/5,t=v["X_T"]/5), family=sm.families.Binomial()).fit()
print("joint early bal + wt gain after W0:", np.round(np.exp(m.params[["e","t"]]),3).to_dict(), np.round(np.exp(m.conf_int().loc[["e","t"]]),3).values.tolist())
