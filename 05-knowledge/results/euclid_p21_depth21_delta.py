# Lossless streaming checkpoints for 21-visible inverse-game packed frames.
# Usage: python p21_depth21_delta.py make BASE.zst TARGET.zst OUT.delta.zst
#        python p21_depth21_delta.py apply BASE.zst OUT.delta.zst TARGET.zst
# Requires NumPy and zstd. Byte differences are modulo 256, including padding.
# The delta binds the full compressed base SHA and full reconstructed raw SHA.
# Use Python without -O: assertion checks enforce the frame contract.
import hashlib, struct, subprocess as sp, sys
import numpy as np
MAG=b'P21DEL1\0'
S=4*258280326
P=4*1024**2
def fh(path):
 h=hashlib.sha256()
 with open(path,'rb') as f:
  while (b:=f.read(P)): h.update(b)
 return h.digest()
def zread(path):
 a=sp.Popen(['zstd','-q','-dc','--',path],stdout=sp.PIPE)
 return a,a.stdout
def zwrite(path):
 a=sp.Popen(['zstd','-q','-1','-f','-o',path],stdin=sp.PIPE)
 return a,a.stdin
def header(f):
 h=f.read(28)
 assert len(h)==28
 v=struct.unpack('<7I',h)
 assert v[0:2]==(922624,20)
 return h,v
mode,base,other,out=sys.argv[1:]
b,bf=zread(base); bh,bv=header(bf)
t,tf=zread(other); z,zf=zwrite(out)
hasher=hashlib.sha256()
if mode=='make':
 th,tv=header(tf)
 zf.write(MAG+fh(base)+struct.pack('<I',bv[2])+th)
 hasher.update(th)
elif mode=='apply':
 assert tf.read(8)==MAG and tf.read(32)==fh(base) and struct.unpack('<I',tf.read(4))[0]==bv[2]
 th,tv=header(tf);hasher.update(th);zf.write(th)
else: raise ValueError(mode)
left=S
while left:
 n=min(left,P)
 a=tf.read(n); c=bf.read(n)
 assert len(a)==len(c)==n
 A=np.frombuffer(a,dtype=np.uint8); C=np.frombuffer(c,dtype=np.uint8)
 if mode=='make': hasher.update(a); zf.write((A-C).tobytes())
 else:
  a=(A+C).tobytes();hasher.update(a);zf.write(a)
 left-=n
tail_n=4*(tv[2]+1)+16*tv[6]
tail=tf.read(tail_n);assert len(tail)==tail_n
hasher.update(tail);zf.write(tail)
digest=hasher.digest()
if mode=='make': zf.write(digest)
else: assert tf.read(32)==digest
assert not tf.read(1) and t.wait()==0
assert len(bf.read())==4*(bv[2]+1)+16*bv[6] and b.wait()==0
zf.close(); assert z.wait()==0
print(mode,bv[2],tv[2],digest.hex(),flush=True)
