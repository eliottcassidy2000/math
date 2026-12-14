# Two mixed traces align separately observed modular frames

The [ramified single-board classification](https://github.com/eliottcassidy2000/math/commit/64fec9cd84ff0d9239101f8e3ce9d8e68b854de3) gives an independent frame I+tJ for each board whose margins remain nonconstant modulo the uniformizer, including zero total. The [unit-anchor result](https://github.com/eliottcassidy2000/math/commit/097f33f2cc93af48b238c894e5e1cdcecee10aef) starts with ordinary traces only and needs 2n−2 mixed reads. Starting with the **full individual spectral fibers** changes the question: one scalar frame per board remains.

**Result.** At a prime dividing n, two mixed traces differing only by one suitable transposition recover the relative frame exactly for any two boards with both margins nonconstant after reduction. Across k such boards a spanning tree of these contrasts aligns them all; every longer registered word then has invariant spectrum under the one remaining common gauge. No unit-total anchor is needed in this promised class. For a pair with both totals units, two actual mixed traces are sharp over odd residue characteristic, and also over residue characteristic two at local precision at least two. This is a finite framed comparison, not a global descent theorem.

## Relative frame formula

Let R be a finite DVR quotient or its residue field; write e=1, w=eᵀ, J=ew, ν=n in R. Put c_i=A_i e, r_i=w A_i and σ_i=w A_i e. Choose one representative of each individually observed fiber. Write C(t)=I+tJ, so C(t)C(u)=C(t+u+νtu) and C(s)^−1=I−βJ with β=s/(1+νs). In a two-letter trace, cycling the factors cancels the common frame and leaves just the relative C(s). The difference from the representative trace is exactly
```
tr(A_i P C(s) A_j Q C(s)^−1) − tr(A_i P A_j Q)
  = s r_j Q c_i − β r_i P c_j − sβ σ_iσ_j.
```
It follows by expanding the two rank-one terms, because e,w are fixed by every registration and J A_i J=σ_i J.

Fix P and difference at Q and Q'. The known piece is the representative difference and the unknown piece is s·r_j(Q−Q')c_i. By swapping a matched pair in one registration we can make the latter coefficient any selected product (r_j[a]−r_j[b])(c_i[u]−c_i[v]). Both margins are nonconstant in the residue field, so an appropriate product is a unit. Thus two actual reads recover s by unit division, even when σ_i=σ_j=0. On a connected comparison graph these relative group parameters align every representative in one frame. On a disconnected graph shifting all frames in just one component leaves all compared words inside that component unchanged, while a cross-component contrast can detect the shift. Hence a connected comparison graph is necessary in this class.

## Sharpness for one fixed pair

For fixed registrations put A=r_j Q c_i, B=r_i P c_j, D=σ_iσ_j. The trace change is a function of s of the form
```
f(s) = ((A−B)s+(νA−D)s²)/(1+νs).
```
If D is a unit, g=νA−D is a unit. For any observed value y=f(s), the other formal quadratic root
```
s' = −(A−B−ν y)/g − s
```
is in the same ring and gives the same trace, since every denominator is a unit. In odd residue characteristic choose s off the single fixed residue of this involution. In residue characteristic two with A−B a unit, the involution has no fixed residue. If A−B is not a unit and precision is at least two, f(s+π^(h−1))=f(s) modulo π^h, since the derivative is zero in the residue field. Thus no choice of one trace can handle every relative frame in these cases. Over F₂ itself the optimal choice may be a single trace; the thicker obstruction is genuinely about precision.

## Exact precision for a comparison contrast

Even outside the nonconstant-margin promise, the contrast formula can be applied *inside the chosen gauge families*. Let R_i and C_i denote the ideals of pairwise differences of row margin r_i and column margin c_i. Allow both directions of taking contrasts. Their full array determines s modulo the annihilator of R_j C_i+R_i C_j: the forward contrasts are linear in s, and the reverse ones linear in β; the difference between two β values is the difference between their s values times a unit. Thus over R=O/π^h an edge sees precisely h−d digits, where d is the lesser (capped at h) valuation of the two product ideals. The group law respects all these congruences. At precision b the frames can be jointly aligned from these contrasts exactly when the edges seeing at least b digits connect the graph. A spanning tree then suffices; otherwise a common shift by π^(b−1) on one component is an undetectable change at that digit. This is a bottleneck connectivity criterion on **contrasts**, not a characterization of all absolute traces or all spectral directions on degenerate boards.

The [older marked integral seam](https://github.com/eliottcassidy2000/abstract-structures/commit/959a7f203fddbccd3f4333c003067ae9bc87677e) supplies the distinction between an integral comparison and a split Fourier frame. The [real mixed-trace construction](https://github.com/eliottcassidy2000/math/commit/190729d345f931a23f2cf4d8d1afd09816848a3a) aligns multiplicative scales instead; the formula above makes the nonsplit local group and its precision explicit.

## Replay

```js
const mod=(x,q)=>(x%q+q)%q;
function perms(n){if(!n)return [[]];return perms(n-1).flatMap(p=>Array.from({length:n},(_,i)=>[...p.slice(0,i),n-1,...p.slice(i)]));}
function star(n){const I=Array.from({length:n},(_,i)=>i),a=[I];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){const p=I.slice();[p[i],p[j]]=[p[j],p[i]];a.push(p);}
for(let i=0;i<n-1;i++)for(let j=i+1;j<n-1;j++){const p=I.slice();p[i]=j;p[j]=n-1;p[n-1]=i;a.push(p);}return a;}
function key(A,q,P){const n=A.length;return P.map(p=>{let a=0,b=0;
for(let i=0;i<n;i++){a+=A[i][p[i]];for(let j=i+1;j<n;j++)b+=A[i][p[i]]*A[j][p[j]]-A[i][p[j]]*A[j][p[i]];}
return [mod(a,q),mod(b,q)].join(",");}).join(";");}
function gauge(A,q,t){const n=A.length,d=A.map(r=>r.reduce((s,x)=>s+x,0)),f=A[0].map((_,j)=>A.reduce((s,r)=>s+r[j],0)),sig=d.reduce((s,x)=>s+x,0);
 let inv=0;for(let a=0;a<q;a++)if(mod(a*(1+n*t),q)===1){inv=a;break;}
 if(!inv)throw Error("not a unit");return A.map((r,i)=>r.map((u,j)=>mod(u+t*d[i]-t*inv*f[j]-t*t*sig*inv,q)));
}
function det(A){if(!A.length)return 1;return A[0].reduce((s,v,i)=>s+(i%2?-1:1)*v*det(A.slice(1).map(r=>r.filter((_,j)=>j!==i))),0);}
function test(n,q){
 const mat=k=>Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>mod(k+3*i+5*j+i*j+i*i,q)));
 const X=mat(1),Y=mat(3),P=perms(n),I=P.find(x=>x.every((v,i)=>v===i));
 let tests=0;
 const trace=(A,B,p,v)=>A.reduce((s,r,i)=>s+r.reduce((t,x,j)=>t+x*B[p[j]][v[i]],0),0);
 const row=A=>A.map(r=>r.reduce((s,x)=>s+x,0));
 const col=A=>A[0].map((_,i)=>A.reduce((s,r)=>s+r[i],0));
 const cX=row(X),cY=row(Y),rX=col(X),rY=col(Y),S=cX.reduce((a,b)=>a+b,0),T=cY.reduce((a,b)=>a+b,0);
 const dot=(a,p,b)=>a.reduce((s,x,i)=>s+x*b[p[i]],0);
 for(let t=0;t<q;t++){
  let inv=0;for(let a=1;a<q;a++)if(mod(a*(1+n*t),q)===1){inv=a;break;}
  const beta=mod(t*inv,q),Z=gauge(X,q,t);
  for(const p of P)for(const v of P){
   const got=mod(trace(Z,Y,p,v)-trace(X,Y,p,v),q);
   if(got!==mod(t*dot(rY,v,cX)-beta*dot(rX,p,cY)-t*beta*S*T,q))throw Error([n,q,t,p,v,got]);
   tests++;
  }
 }return tests;
}
const out=[test(2,8),test(3,9),test(4,4)];
if(String(out)!=="32,324,2304")throw Error(out);
```
