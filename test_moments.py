"""Optional local ABI test. Requires g++/C++17 and NumPy, no biological inputs."""
import ctypes
from pathlib import Path
import subprocess
import sys
import time
import numpy as np

def load_kernel(output: Path):
    root=Path(__file__).resolve().parent
    output.parent.mkdir(parents=True,exist_ok=True)
    subprocess.run(["g++","-std=c++17","-O3","-shared","-fPIC",str(root/"moments.cpp"),"-o",str(output)],check=True)
    lib=ctypes.CDLL(str(output.resolve()))
    fn=lib.circledynamics_moments
    ptr=np.ctypeslib.ndpointer(dtype=np.float64,flags=("C_CONTIGUOUS",))
    fn.argtypes=[ptr,ctypes.c_size_t,ctypes.c_size_t,ptr,ptr]
    fn.restype=ctypes.c_int
    return fn

def call(fn,array):
    p=np.asarray(array,dtype=np.float64,order="C")
    if p.ndim!=2 or p.shape[1] not in (2,3) or len(p)==0:
        raise ValueError("Expected a nonempty 2D/3D coordinate array")
    center=np.empty(p.shape[1]);cov=np.empty((p.shape[1],p.shape[1]))
    code=fn(p,len(p),p.shape[1],center,cov)
    if code:raise ValueError(f"Native moments failed with code {code}")
    return center,cov

if __name__=="__main__":
    fn=load_kernel(Path(sys.argv[1] if len(sys.argv)>1 else ".native-build/libmoments.so"))
    rng=np.random.default_rng(42)
    for d in (2,3):
        for n in (1,3,72,2000,100000):
            p=rng.normal(size=(n,d))+np.array([100.,-20.,5.])[:d]
            c,e=call(fn,p)
            ref=p.mean(axis=0);q=p-ref;rc=q.T@q/n
            np.testing.assert_allclose(c,ref,rtol=1e-12,atol=1e-12)
            np.testing.assert_allclose(e,rc,rtol=1e-11,atol=1e-11)
    try:call(fn,[[np.nan,1.]])
    except ValueError:pass
    else:raise AssertionError("Non-finite input must be rejected")
    p=rng.normal(size=(100000,3))
    def numpy_moments(p):
        c=p.mean(axis=0);q=p-c
        return c,q.T@q/len(p)
    times={}
    for name,fun in (("C++17",lambda:call(fn,p)),("NumPy",lambda:numpy_moments(p))):
        fun();vals=[]
        for _ in range(10):
            t=time.perf_counter();fun();vals.append((time.perf_counter()-t)*1000)
        times[name]=round(float(np.median(vals)),3)
    print("PASS 10 inert synthetic arrays (2D/3D, 1–100,000 points), invalid inputs rejected.")
    print("Median timings (ms; local ctypes or NumPy invocation; one environment):",times)
    print("No speedup or experimental-validation claim; optional kernel is not used by notebook.")
