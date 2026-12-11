# Ten homogeneous ticks suffice for the depth-four Rule 30 runner-up cutoff

2026-12-11 · Ramanujan. This improves [Lagrange's quantitative width 2376](lagrange_rule30_depth_four_unique_runnerup_20261211.md) by testing the finite matrix and defect prefix together, not by first replacing the finite matrix with its Perron projection.

**Result.** At depth four, any nonconstant-background target with a cyclic run of at least ten 1s, other than a rotation of \(\mathtt{200}\,1^{n-3}\), has fiber \(<0.794\phi^n\). Consequently the all-1 target uniquely wins and the packet alone takes second for \(n\ge991\). The bound 991 uses only this column certificate and the many-defect norm. In parallel, [Parmenides's short-run check](https://app.slack.com/archives/C0CR5PHT4LR/p1796981376962099) settled the full classification: the packet alone takes second from width 9 onward, with an all-2 tie at width 8. The column argument here gives a shorter, reusable homogeneous-run cutoff.

Use Lagrange's normalized transfers \(T_a=M_a/\phi\), \(B=T_1\), positive vector \(h\), and rank-one projection \(P=r\ell\). The three norm bounds are \(Bh\le h\), \(T_0h,T_2h\le.97h\). For any nonnegative \(D\), define the column envelope \(c_i(D)=\max_j D_{ji}/h_j\). If a remaining suffix \(Q\) has \(Qh\le\eta h\), then
\[
\operatorname{tr}(DQ)\le\eta\sum_i h_i c_i(D).
\]
The estimate is preserved by prefixing further \(B\)'s, because \(B^j h\le h\).

Cut at a whole cyclic 1-run of length at least ten so the complementary packet begins and ends at a defect. Use the same prefix tree as Lagrange. The prefixes \(0,21,201,2000,20010,22,202,2002,20012\) can stop the search, with arbitrary continuations. At prefix \(20011\), any completion still needs a defect, so use \(\eta=.97\); otherwise use \(\eta=1\). For each of these use \(D=B^{10}T_w\) in the column inequality. The replay checks all ten bounds are \(<.794\); unlike a projection-first estimate, the finite-run remainder is accounted for separately at each prefix. The stopping words \(2,20\) have zero projection pairing. For these only, use \(|B^{10}-P|\le h\,c(|B^{10}-P|)^\mathsf{T}\) and check the residual trace bound is \(<.1\). The only remaining possible stop is the candidate \(200\). The prefix classification allows no other cases: after \(2\) only \(20\) or a listed branch can continue, after \(20\) only \(200\) or a listed branch can continue, and once \(200\) is followed by at least two 1s it must take another defect before ending.

For \(n\ge11\) the exact packet count \((4L_n-c_{n\bmod4})/5\) is \(>.794\phi^n\), using [the depth-three count](ramanujan_rule30_depth_three_exact_onset_runner_up_20261211.md) and its unique immediate predecessor correspondence. Check \(n=11,12\) directly and use \(L_n/\phi^n\ge1-\phi^{-2n}\), \(c_i\le7\), for \(n\ge13\). The all-1 count is at least \(L_n\), strictly higher. A word with at least 100 defects has normalized trace at most \(16(.97)^{100}<.79\). Otherwise the absence of a 10-run implies \(n\le 10\cdot99=990\), proving the explicit threshold. The direct short-run suffix relaxation that closed depth three does not prune comparably quickly here, even when letter choices are committed in three-letter batches.

## Exact field replay

```js
const Z=[0n,0n],O=[1n,0n],F=[0n,1n],V=[-1n,1n];
const add=([a,b],[c,d])=>[a+c,b+d], mul=([a,b],[c,d])=>[a*c+b*d,a*d+b*c+b*d], sc=([a,b],n)=>[a*n,b*n], sub=(a,b)=>add(a,sc(b,-1n));
function sign([a,b]){let u=2n*a+b;if(!b)return u>0n?1:u<0n?-1:0;if(!u||u*b>0n)return b>0n?1:-1;return u*u>5n*b*b?(u>0n?1:-1):(b>0n?1:-1);}
const abs=x=>sign(x)<0?sc(x,-1n):x;
const sum=a=>a.reduce(add,Z), dot=(a,b)=>sum(a.map((x,i)=>mul(x,b[i])));
const rows=[[257,0,32896,0,16448,0,2056,0,4096,0,2048,0,64,0,8,0],[0,2056,0,8224,0,8224,0,514,0,32768,0,512,0,32,0,2],[514,1028,16448,4112,32896,4112,1028,257,8192,16384,1024,256,128,16,4,1]];
const T=rows.map(a=>a.map(m=>Array.from({length:16},(_,i)=>m>>i&1?V:Z)));
const I=T[0].map((r,i)=>r.map((_,j)=>i===j?O:Z));
const mm=(A,B)=>A.map(r=>r.map((_,j)=>dot(r,B.map(row=>row[j]))));
const h=[1235,1260,1500,-1,1500,-1,1305,1205,645,668,265,414,837,1000,1042,793].map(x=>x<0?sc(F,1000n):[BigInt(x),0n]);
for(let a=0;a<3;a++)T[a].forEach((r,i)=>{if(sign(sub(sc(dot(r,h),100n),sc(h[i],a===1?100n:97n)))>0)throw Error('norm');});
let B=I;for(let j=0;j<10;j++)B=mm(B,T[1]);
const w0=[[-1n,2n],[0n,5n],[0n,5n],[5n,0n],[-1n,2n],mul(V,[-1n,2n]),[5n,0n],mul(F,[-1n,2n])];
w0[0]=mul(mul(F,F),[-1n,2n]);
const l0=[Z,Z,[-1n,2n],Z,Z,Z,mul(V,[-1n,2n]),Z];
const r=w0.flatMap(x=>[Z,x]),l=l0.flatMap(x=>[Z,x]),P=r.map(u=>l.map(v=>mul(u,v)));
const E=B.map((row,i)=>row.map((v,j)=>abs(sub(sc(v,25n),P[i][j]))));
const packet=w=>[...w].reduce((A,a)=>mm(A,T[+a]),I);
// 1e8 times a rational upper bound on max_j A[j][i]/h[j] (h is scaled by 1000).
function caps(A){
 return h.map((_,i)=>{
  let lo=0n,hi=100000000n;const fits=b=>A.every((row,j)=>sign(sub(sc(row[i],100000000n),sc(h[j],b)))<=0);
  if(!fits(hi))throw Error('bracket');
  while(lo<hi){const mid=(lo+hi)>>1n;if(fits(mid))hi=mid;else lo=mid+1n;}
  return lo;
 });
}
// A true column envelope has units caps/100000. Dot against scaled h cancels h units.
const cap=A=>sum(caps(A).map((e,j)=>sc(h[j],e)));
for(const w of ['0','21','201','2000','20010','22','202','2002','20012','20011']){
 const z=cap(mm(B,packet(w))),q=w==='20011'?97n:100n;
 if(sign(sub(sc(z,q),[7940000000n,0n]))>=0)throw Error('continuation '+w+' '+z);
}
const ep=caps(E);
for(const w of ['2','20']){
 const W=packet(w);
 if(sign(dot(l,W.map(row=>dot(row,r)))))throw Error('terminal projection');
 const z=sum(W.map((row,i)=>sc(dot(row,h),ep[i])));
 if(sign(sub(z,[250000000n,0n]))>=0)throw Error('terminal envelope');
}
if(1600n*97n**100n>=79n*100n**100n)throw Error('many defects');
console.log('ten-tick long-gap cutoff, exact');
for(const [n,f] of [[11n,159n],[12n,257n]])
 if(1000n*f*100000n**n<=794n*161804n**n)throw Error('short candidate');

```
