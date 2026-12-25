"""Bend loss of the narrowest TM strips at 10 and 15 deg (wall_shape_bend.solve) -> results/final_checks/data/bend.json. Femwell environment."""
import gc
import json

import wall_shape_bend as b
if __name__=='__main__':
    out=[]
    for t in [('TM',400,10,100,{}),('TM',400,15,100,{}),('TM',450,15,100,{})]:
        r=b.solve(t); out.append(r); gc.collect(); print(r['a0'],r['W'],r['loss_dB_per_cm'],r['n_eff'],r['straight'],r['te_fraction'],flush=True)
        json.dump(out,open('../results/final_checks/data/bend.json','w'),indent=1)
