# give every link under a folder the date of the file it points to
import os,sys
from concurrent.futures import ThreadPoolExecutor
def one(p):
    t=os.stat(p); l=os.lstat(p)
    if l.st_mtime_ns==t.st_mtime_ns: return 0
    os.utime(p,ns=(t.st_atime_ns,t.st_mtime_ns),follow_symlinks=False); return 1
def links():
    for d,ds,fs in os.walk(sys.argv[1]):
        for f in fs:
            p=os.path.join(d,f)
            if os.path.islink(p): yield p
n=c=0
with ThreadPoolExecutor(32) as ex:
    for r in ex.map(one,list(links())): n+=1; c+=r
print('links',n,'redated',c)
