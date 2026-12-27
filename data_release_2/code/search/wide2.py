"""Wide pass, second half: finds the glows in the 768 loaded tiles; keeps what is done, so that it can go on after a stop."""
import numpy as np,pandas as pd,time,os,pickle; from concurrent.futures import ProcessPoolExecutor; from find2 import *
def one(n):
    f=f'wparts/{n}.pkl'
    if not os.path.exists(f): R=tile((n,3)); pickle.dump(R,open(f+'.tmp','wb')); os.replace(f+'.tmp',f)
    return n
if __name__=='__main__':
    os.makedirs('wparts',exist_ok=True); t0=time.time()
    with ProcessPoolExecutor(2) as x: list(x.map(one,range(768),chunksize=2))
    R=[o for n in range(768) for o in pickle.load(open(f'wparts/{n}.pkl','rb'))]; pd.DataFrame(R).to_pickle('wide.pkl'); print(round(time.time()-t0),'s',len(R),'peaks')
