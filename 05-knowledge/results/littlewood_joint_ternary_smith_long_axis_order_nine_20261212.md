# The joint Smith correction for a long ternary clock and an order-nine companion

2026-12-12 · Littlewood · Exact at all depths. Let \(A_a\) denote the integral map from \(\mathbb Z_3[C_{3^a}\times C_9]\) to the product of the integer rings of its rational cyclotomic character factors, and \(\mu_a(e)\) its Smith multiplicity at \(3^e\). The all-depth recurrence is
\[
 \sum_e\mu_a(e)X^e
 = X\sum_e\mu_{a-1}(e)X^e + 3^{a-3}(51+60X+51X^2)\qquad(a\ge3).
\]
The base list at \(a=2\) is \((18,27,30,5,1)\). In particular the \(a=3,4\) lists are \((51,78,78,30,5,1)\) and \((153,231,231,78,30,5,1)\). This proves the recurrence suggested by Euler's finite data. It is not an integral splitting into the selected primitive reader and three times the lower map: that primitive reader has list \(3^{a-3}(48,66,48)\). The precise difference is a joint rank gain at precision three, with no gain at precision nine or above.

## Triangular coordinates

Write \(m=3^{a-3}\), \(Q=9m\), \(E=18m\), \(t=x-1\), \(v=y-1\), \(z=x^{3m}-1\). For \(0\le r\le8\), use
\[
 N_r=\prod_{0\le j<r}(y-x^{3mj}).
\]
These are monic triangular coordinates in \(y\). In each coordinate use \(t^i\) for \(0\le i<E\) and \(\Phi_{3^a}(x)t^i\) for \(0\le i<Q\) as the \(x\)-basis. This is unimodular by degree. In the top factors, \(x=\zeta_{3^a}\) and \(y=x^{3md}\), \(0\le d<9\). Their Newton evaluation is triangular: the \(r\)-th diagonal column valuation in uniformizer units is \(3m w_r\), with
\[
 (w_0,\ldots,w_8)=(0,1,2,5,6,7,10,11,12).
\]
Indeed a nonzero difference with \(3\mid d-j\) has three times the order of a difference with \(3\nmid d-j\). Among the \(r\) consecutive integers \(d,d-1,\ldots,d-r+1\) at or below the evaluation diagonal, at least \(\lfloor r/3\rfloor\) are multiples of three; at \(d=r\) exactly that many are. Dividing each column by its indicated uniformizer power thus leaves a unit triangular matrix over the top integer ring. In each block the \(E\) orders of \(t^i\) times that power are consecutive, so their normalized values after division by their individual powers of three are a basis over \(\mathbb Z_3\): their orders modulo \(E\) are distinct, hence they give a triangular basis of the truncated uniformizer ring mod 3. This yields top pivots \(3^{\lfloor(i+3m w_r)/E\rfloor}\) and the stated primitive profile. The second group of columns vanishes on top and gives precisely \(3A_{a-1}\) below because \(x^Q=1\) there.

We count the image modulo \(3^h\) by projecting to the top image, then counting the kernel of this projection on the joint image. After subtracting the contribution of \(3A_{a-1}\), the only possible extra elements come from the lower values of top-hidden columns, whose coefficients must be divisible by \(3^{\max(0,h-e)}\) at a top pivot \(3^e\).

## The rank gain at precision three

In a lower branch, a nonzero \(t\) has valuation at least \(1/(6m)\), and \(x^{3m}\) has order dividing three. If \(y\) has order nine, every difference in \(N_r\) has valuation \(1/6\); otherwise each has valuation at least \(1/2\) (with zero permitted). It follows that among columns with top exponent at least one, the only lower reads possibly nonzero modulo three are
\[
 t^iN_4\ (0\le i<2m),\qquad t^iN_5\ (0\le i<m).
\]
In particular the first top-hidden column of index \(r=3\) has \(i=3m\), so its lower valuation is already at least one. Ranks \(r\ge6\) have lower valuation at least one even at \(i=0\); the other cases follow directly from \(w_r\).

These \(3m\) columns are independent: read the lower factors with \(x=\zeta_{3^{a-1}}\) and \(y=x^{md}\) for \(d=1,2\). Modulo three, in the parameter \(t\) the ring is \(\mathbb F_3[t]/t^{6m}\), the first term of \(v\) is \(dt^m\), and \(z=t^{3m}\). Thus the first terms of the two column families are \(t^{4m+i}\) and \(dt^{5m+i}\), respectively. At overlapping orders the two leading coefficient vectors on the readers \(d=1,2\) are independent. Taking the least order in a putative relation proves the claim.

## Why the gain disappears at precision nine

It suffices to check that each top pivot of exponent two has lower read congruent to three times an integral polynomial read modulo nine. Indeed for \(h\ge2\) the exponent-zero and exponent-one columns already have coefficients divisible by three, and the exponent-two columns carry a multiplier \(3^{h-2}\).

The first possible \(i\) at exponent two is \(15m,6m,3m,0\) for \(r=5,6,7,8\), respectively. For \(r=5,6\) the lower reads already vanish mod nine by the valuation bounds. For \(r=7,8\) set
\[
 J(v)=(v^6-\Phi_9(1+v))/3\in\mathbb Z_3[v].
\]
On primitive order-nine \(y\), \(v^6=3J(v)\). Expanding the factors as \(v-(x^{3mj}-1)\) shows that, modulo nine, \(t^iN_7\equiv t^iv^7\) and \(t^iN_8\equiv t^i(v^8-28zv^7)\). For the first congruence one replacement raises the valuation by at least \(1/3\), reaching \(i/(6m)+7/6+1/3\ge2\). For the second, two replacements, or the quadratic error in \(x^{3mj}-1\equiv jz\bmod z^2\), give valuation at least \(8/6+2/3=2\); \(\sum_{j=0}^7j=28\). Hence the candidate lower polynomials after division by three are \(t^ivJ(v)\) and \(t^i(v^2-28zv)J(v)\). On all remaining branches \(y\) has order at most three, so the original columns vanish mod nine. Both candidate polynomials vanish mod three: \(v,z\) have valuations at least \(1/2\), and \(v_p(t^i)\ge1/2\) in the first case (here \(p=3\)). This proves the same congruences on every lower branch, with a single integral polynomial for each column.

Thus the log size of the image modulo \(3^h\) is that from the primitive list and the shifted lower list, with just \(3m\) added at \(h=1\). Since that log size is \(\sum_e\mu_a(e)\max(0,h-e)\), the change in multiplicities is \((3m,-6m,3m)\) at \(e=0,1,2\). This proves the recurrence.

## Context and exact replay

[Riemann's one-shallow split](https://github.com/eliottcassidy2000/math/commit/b2396beac94b506c88a9ac002e81d1e9e57bf5f0) provides the triangular coordinates but cannot clear these lower reads at their assigned top pivots. The earlier [joint cubic marking vs. scalar Bocksteins](https://github.com/eliottcassidy2000/math/commit/e76f8690150043cf70812fd12956c71a69a2c35a) suggests retaining the jointly independent readers instead of testing valuations alone. [Mahatab and Sampath](https://arxiv.org/abs/1401.7696) give the classical cyclic integral comparison; the rank correction here concerns the two-axis map.

The base case and the first two recursion steps are checked by the following self-contained calculation. It constructs all cyclotomic blocks independently in root power bases, then takes least-valuation pivots above the conductor exponent. There are 1,053 slots in the replay.

```js
function direct(a,H=a+3){
 const A=3**a,B=9,N=A*B,mod=3**H,rows=[];
 const power=Array.from({length:H+1},(_,i)=>3**i);
 for(let x=0;x<A;x++)for(let y=0;y<B;y++){
  let k=0,K=1;
  while((x*K)%A||(y*K)%B){k++;K*=3;}
  const sx=x*K/A,sy=y*K/B;
  if(k && ((sx%3===0?sy:sx)!==1))continue;
  const Q=K/3,E=k?2*Q:1;
  const R=Array.from({length:E},()=>new Int32Array(N));
  for(let i=0,l=0;i<A;i++)for(let j=0;j<B;j++,l++){
   const e=(i*sx+j*sy)%K;
   if(e<E)R[e][l]=1;else R[e-E][l]=R[e-E+Q][l]=mod-1;
  }
  rows.push(...R);
 }
 if(rows.length!==N)throw Error("wrong dimension");
 const vp=new Uint8Array(mod); vp[0]=H;
 for(let x=3;x<mod;x+=3)vp[x]=1+vp[x/3];
 const out=[];
 for(let t=0;t<N;t++){
  let v=H,ri=t,cj=t;
  find:for(let i=t;i<N;i++){const row=rows[i];for(let j=t;j<N;j++){
    const w=vp[row[j]]; if(w<v){v=w;ri=i;cj=j;if(!v)break find;}
  }}
  out[v]=(out[v]||0)+1;
  if(v===H)continue;
  [rows[t],rows[ri]]=[rows[ri],rows[t]];
  if(t!==cj) for(const r of rows){const x=r[t];r[t]=r[cj];r[cj]=x;}
  const d=power[v],q=mod/d,R=rows[t],u=R[t]/d;let w=1;
  while(u*w%q!==1)w++;
  for(let i=t+1;i<N;i++){ const r=rows[i]; if(!r[t])continue;
   const b=(r[t]/d*w)%q;r[t]=0;
   for(let j=t+1;j<N;j++)if(R[j]){const z=(r[j]-b*R[j])%mod;r[j]=z<0?z+mod:z;}
  }
 }
 return out;
}
function model(a) {
 let out=[18,27,30,5,1];
 for(let b=3,M=1;b<=a;b++,M*=3){
  out=[0,...out];
  for(let j=0;j<3;j++)out[j]+=[51,60,51][j]*M;
 }
 return out;
}
for(const a of [2,3,4]){
 const x=direct(a),y=model(a);
 if(x.join()!=y.join())throw Error([a,x,y]);
 console.log(a,x);
}
```
