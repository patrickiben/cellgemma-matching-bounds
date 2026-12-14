"""Range-checked public transfers. Allow fresh byte ranges to be retried independently."""
import hashlib, pathlib, tempfile, re, os, shutil, subprocess, sys, time
from concurrent.futures import ThreadPoolExecutor
def block(url,start,end,size):
    with tempfile.TemporaryDirectory() as tmp:
        for n in range(5):
            try:
                header=pathlib.Path(tmp)/"header"
                data=subprocess.check_output(['curl','-q','-fsSL','--connect-timeout','15','--max-time','140','-D',str(header),'--max-filesize',str(end-start+1),'-r',f'{start}-{end}',url])
                if len(data)!=end-start+1 or f'content-range: bytes {start}-{end}/{size}' not in header.read_text().lower().splitlines():
                    raise ValueError('unexpected range')
                return data
            except (subprocess.CalledProcessError,ValueError):
                if n==4: raise
                time.sleep(2**n)
def stream(url,size,width=32*1024**2,jobs=3):
    def part(i):return block(url,i,min(i+width,size)-1,size)
    with ThreadPoolExecutor(jobs) as pool:
        q=[]
        for i in range(0,size,width):
            q.append(pool.submit(part,i))
            if len(q)>=jobs:yield q.pop(0).result()
        for task in q:yield task.result()
if __name__=="__main__":
    url,n=sys.argv[1:3];n=int(n)
    t=time.monotonic()
    a=block(url,0,33554431,n)
    print(len(a),a[:12],time.monotonic()-t,hashlib.sha256(a).hexdigest())
