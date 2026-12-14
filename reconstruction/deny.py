import sys,socket,os,pathlib
for path in sys.argv[1:]:
    try:open(path,'rb').read(1)
    except PermissionError:print('Correctly denied access to comparison input',flush=True)
    else:raise RuntimeError('reference files accessible')
try:socket.socket().connect(('127.0.0.1',9))
except PermissionError:print('socket operation denied',flush=True)
else:raise RuntimeError('network not blocked')
import numpy,mlx.core as mx
from mlx_lm.models.gemma4_text import Model
import h5py,scipy.optimize
v=mx.array([1.,2.,3.]);print(float(mx.sum(v*v)),numpy.__version__,h5py.__version__)
