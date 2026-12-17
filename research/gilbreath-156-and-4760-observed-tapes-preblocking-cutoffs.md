# Preblocking two observed first-drop records

Use the full physical support, not just the two marked windows. The 156-span witness from the [billion census](https://github.com/eliottcassidy2000/math/blob/8cb18ce905f60e695e7dc3e54653c0f82112f13e/research/gilbreath-actual-first-drop-span-billion-156-and-15610.md) has exactly 12 prime sites; the 4,760-span record from the [two-billion census](https://github.com/eliottcassidy2000/math/blob/8bc8d6c8c9ad4df1463dd7ca8e3461d0276add69/research/weil-gilbreath-five-six-bit-uncapped-through-two-billion.md) has 225. For each, ask for the least prime cutoff at which a wheel phase can preserve every marked site and force every other odd site composite. This is the [phase-versus-tape distinction](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/wheel-phase-clipping-and-bridge-facets.md), not a claim of another prime occurrence.

| Span | Exact cutoff or bracket | Cutoff in the actual observed phase |
|---:|---:|---:|
| 156 | **53** | 6733 |
| 4760 | **673–911** | 31627 |

For span 156, the half-offset prime support is 0,2,8,23,30,33,45,47,53,60,75,78. Writing each veto as (p,r), i.e. start A ≡ -2r mod p, the upper certificate is
```
(3,1) (5,4) (7,6) (11,6) (13,12) (17,15) (19,16) (23,11)
(29,13) (31,5) (37,26) (41,18) (43,22) (47,21) (53,3)
```
It gives A=1619587317630618247 mod 32589158477190044730. Exhaustive branching through 47 follows the [span-168 cover method](https://github.com/eliottcassidy2000/math/blob/ff12ba1c5d097c5aaf90bc81ccde8da15f03b6e5/research/gilbreath-actual-168-support-sharp-preblocking-prime-59.md). At A=155646703 the actual bottleneck is A+58=6733·23117.

For span 4760, trial-divide at the observed start 1132339301 to recover the entire support (including the 213 prime sites outside the two six-prime windows). Its single-choice primes leave 390 odd sites not yet preblocked. At cutoff 661, a nonnegative weighted residue-cover dual charges these sites total weight 252985; the sum of the heaviest allowed residue at each remaining prime is 252702. Thus no wheel through 661 can preblock the tape, even though the unweighted individual obstruction goes only to 199. The deterministic greedy upper certificate below covers the survivors by 911. At the observed start the bottleneck is A+2180=31627·35803. We do not settle which prime in 673–911 is optimal.

### Exact replay

```js
function short(ps){
const cert=[];
const S=[0,2,8,23,30,33,45,47,53,60,75,78];
const U=Array.from({length:79},(_,i)=>i).filter(i=>!S.includes(i));
const P=ps;
const bits=U.map((_,i)=>1n<<BigInt(i));
const pop=x=>{let n=0;for(;x;x&=x-1n)n++;return n;};
const V=P.map(p=>{
 const R=new Set(S.map(x=>x%p));
 return Array.from({length:p},(_,r)=>R.has(r)?0n:
   U.reduce((m,x,i)=>m|(x%p===r?bits[i]:0n),0n)).filter(Boolean)
   .sort((a,b)=>pop(b)-pop(a));
});
const I=bits.map(b=>V.flatMap((v,j)=>v.filter(x=>x&b).map(x=>[x,j])));
const memo=new Map();
let calls=0;
function cover(m,used){
 if(!m)return true;
 calls++;
 let q=memo.get(used);if(q?.has(m))return false;
 let cap=0;
 for(let j=0;j<P.length;j++)if(!(used&(1<<j))){
  let z=0;for(const x of V[j])if(x&m)z=Math.max(z,pop(x&m));cap+=z;
 }
 if(cap<pop(m))return false;
 let a=null;
 for(let j=0;j<I.length;j++)if(m&bits[j]){
  const z=I[j].filter(([,j])=>!(used&(1<<j)));
  if(!z.length)return false;
  if(!a||z.length<a.length)a=z;
  if(a.length===1)break;
 }
 a.sort(([x],[y])=>pop(y&m)-pop(x&m));
 for(const [x,j] of a)if(cover(m&~x,used|(1<<j))){const k=U.findIndex((v,i)=>(x>>BigInt(i))&1n); cert.push([P[j],U[k]%P[j]]);return true;}
 if(!q){q=new Set();memo.set(used,q);}q.add(m);
 return false;
}
return [cover((1n<<BigInt(U.length))-1n,0),calls,cert];
}
const pr=n=>{if(n<2)return false;for(let d=2;d*d<=n;d++)if(n%d===0)return false;return true};
const ps=Array.from({length:909},(_,i)=>i+3).filter(pr);
const [fail,calls]=short(ps.filter(p=>p<=47));
if(fail||calls!==198315||!short(ps.filter(p=>p<=53))[0])throw Error("short");
const A=1132339301, S=[], U=[];
for(let j=0;j<=2380;j++)(pr(A+2*j)?S:U).push(j);
const R=ps.map(p=>{
 const forbidden=new Set(S.map(x=>x%p));
 const z=Array.from({length:p},()=>[]);
 for(const x of U)if(!forbidden.has(x%p))z[x%p].push(x);
 return [p,p-forbidden.size,z];
});
const V=U.filter(x=>!R.some(([p,f,z])=>f===1&&z[x%p].length));
const W="a5.e5.j4.ho.lm.o0.8q.fr.n9.9m.f1.jn.gw.gl.jy.ci.c3.ek.hq.lx.no.io.rd.b6.pj.d5.pv.ea.ei.ib.6.mv.hg.if.0.aq.ai.mq.pi.mt.j4.kx.id.du.7v.i2.no.jg.o7.mh.pg.je.j2.5w.pg.59.hh.gh.9h.g5.m1.j8.p8.mi.gj.a8.g2.3.g1.hf.fc.d4.nv.mg.7v.jd.e6.0.q9.d8.df.ab.o6.f3.o8.pe.3w.fr.kz.iv.k2.g3.0.lz.g7.9n.mg.g3.ol.5s.3.kj.gr.fb.gl.97.pm.kj.n1.e0.jo.gy.o1.25.ca.jr.kv.c1.o6.n5.pn.6g.fq.mb.r6.m2.kd.iu.e6.g7.8f.mv.qo.r9.7a.h8.rm.10.sg.ig.ie.nv.n3.my.71.cc.gf.fn.fa.eb.nz.sg.s9.f5.g7.ry.pl.q4.0.r1.gd.q1.aj.eg.k4.id.ky.sg.pa.op.sg.j2.h6.oe.or.jx.sg.p9.s2.lh.b3.sg.g0.jz.kq.s3.oc.p5.i5.p3.mn.9n.aj.qu.e1.gw.lj.mp.n7.qo.jb.jt.ie.4s.ic.aj.q3.pu.nk.7y.oh.oh.qr.sd.h6.ph.im.m6.2y.qq.rk.p0.od.i6.jt.2t.pu.is.gd.lx.fx.ng.j4.i9.cb.ns.jp.lm.k2.gl.li.jc.qd.gl.o4.72.i5.fe.e8.kj.gh.rq.em.dm.iv.jp.r0.sd.h7.47.d3.iw.of.8a.c2.ms.lg.pq.ft.jq.as.6v.n1.io.80.m8.fi.lm.fj.ki.hd.ge.m9.lb.i2.ni.ic.mk.jw.qj.d9.my.ei.sg.al.57.jp.fh.p3.ie.m7.hx.py.km.fz.p0.a1.1z.8b.na.hs.cm.ll.qv.ba.pr.mr.hh.l0.mm.ds.da.lb.rn.e6.hj.z.e2.k1.kn.a5.55.lc.gh.hg.o2.no.hl.fc.il.r7.er.nj.ax.9u.n2.cz.ia.qo.be.cq.ia.p3.x.iz.f9.of.qx.ko.9p.d1.ct.5p.ic.n1.os.48.p2.ba.f7.8q.eb.op.ib.ki.ck.6u.96.h8.7a.og.pg.g4.gh.j2.am.sd.k1.6w.c6".split(".").map(t=>parseInt(t,36));
const w=new Map(V.map((x,i)=>[x,W[i]]));
let mass=W.reduce((a,b)=>a+b,0), cap=0;
for(const [p,f,z] of R)if(p<=661&&f>1)cap+=Math.max(...z.map(r=>r.reduce((u,x)=>u+(w.get(x)??0),0)));
if(S.length!==225||V.length!==390||W.length!==390||mass!==252985||cap!==252702||mass<=cap)throw Error("long lower");
const live=new Set(V);let last=0;
for(const [p,f,z] of R)if(f>1){
 let m=0,best=[];
 for(const v of z){let n=0;for(const x of v)if(live.has(x))n++;if(n>m){m=n;best=v;}}
 if(m){for(const x of best)live.delete(x);last=p;}
 if(!live.size)break;
}
if(live.size||last!==911)throw Error("long upper");
```
