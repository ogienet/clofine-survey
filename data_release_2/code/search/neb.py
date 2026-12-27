"""Small tools for HiPS tiles: which tile, which pixel, which place on the sky."""
import numpy as np, healpy as hp
W=512; K=9
def _spread(v):
    v=np.asarray(v,dtype=np.int64); r=np.zeros_like(v)
    for b in range(K+3): r|=((v>>b)&1)<<(2*b)
    return r
def pix2sky(order,npix,col,row):                              # col, row as in the FITS array a[row,col]
    i=np.floor(np.asarray(row)).astype(int); j=np.floor(np.asarray(col)).astype(int); sub=_spread(W-1-i)|(_spread(j)<<1)   # FITS order: row 0 is the lowest row; checked on Abell 39
    return hp.pix2ang(2**(order+K),(int(npix)<<(2*K))+sub,nest=True,lonlat=True)
def sky2pix(order,ra,de):
    p=hp.ang2pix(2**(order+K),ra,de,nest=True,lonlat=True); n=p>>(2*K); s=p&((1<<(2*K))-1); x=np.zeros_like(s); y=np.zeros_like(s)
    for b in range(K): x|=((s>>(2*b))&1)<<b; y|=((s>>(2*b+1))&1)<<b
    return n,y,W-1-x                                          # tile, col, row (FITS order; in a PNG as read the row is x)
