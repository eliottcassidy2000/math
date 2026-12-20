# A root-variance invariant lowers the sextic forcing bound to 42

Every strictly increasing run of **42** values of a real polynomial of degree at most six, evaluated on consecutive integers, has a consecutive eight-site subwindow with a zero or repeated entry in its absolute-difference board starting from the seven gaps. This improves the [43-site certified bound](https://github.com/eliottcassidy2000/math/blob/4fbf4e35ed592a375349f37692d6b1f75aaabab8/research/littlewood-gilbreath-sextic-forty-three-site-bound.md). Sharpness remains open.

## The missing read is root variance

Let P be monic with degree d≥3, mean root μ, and mean squared deviation V. Its centered coefficient of x^(d−2) is −dV/2. Center the forward difference at μ−1/2 and divide by d to make it monic. In centered coordinates it is [P(μ+x+1/2)−P(μ+x−1/2)]/d, so its x^(d−3) coefficient is

    −(d−2)V/2 + (d−1)(d−2)/24.

Consequently the new variance V' is (d−2)V/(d−1)−(d−2)/12. Thus V_k/(d−k−1)+k/12 is constant on the signed difference rows of degree at least two. This coefficient identity holds algebraically even if an intermediate row is omitted from observation.

For s distinct real roots in open bins (n_i,n_i+1), V = s^−2 Σ_{i<j}(r_j−r_i)². Replacing distances by n_j−n_i−1 and n_j−n_i+1 gives an open lower and upper bound. Complete bins in different rows must give intersecting ranges for the common variance expression. The replay uses the integer units 432 for this test.

## The 42-site cover

The [root-cover method](https://github.com/eliottcassidy2000/math/blob/4fbf4e35ed592a375349f37692d6b1f75aaabab8/research/littlewood-gilbreath-sextic-forty-three-site-bound.md) says that if no board fails, the 35 starts are covered by sign-crossing intervals of lengths 5,4,3,2, in multiplicities at most 4,3,2,1. Lower degrees cannot cover the starts. The total available length is 40; an irredundant cover may omit nothing, one interval of any length, or a length-3 plus length-2 pair. All remaining waste is assigned to end clipping or the overlap of adjacent intervals. Interlacing and the centroid from the earlier note are applied only when the relevant rows report every root.

| Omitted lengths | Valid end bins | Interlace | Centroid | Variance |
|:--|--:|--:|--:|--:|
| None | 36,688,960 | 36,012 | 508 | 0 |
| 5 | 5,040 | 168 | 0 | 0 |
| 4 | 37,800 | 12,600 | 208 | 4 |
| 3 | 138,040 | 3,944 | 36 | 36 |
| 2 | 276,640 | 880 | 416 | 0 |
| 3 and 2 | 280 | 8 | 8 | 6 |

In every survivor the quartic row is complete, so its marked roots bound the coefficients by Vieta. Each omitted sign crossing is accounted for by inserting its missing root at every possible ordinal position. For a partial cubic or quadratic the preceding complete row forces all the roots real in the discrete interlace bins; for the linear row there is either one real root or no sign constraint to check. Weak sign constraints leave bounded polyhedra. On the four, thirty-six and six survivors, this gives 12, 72 and 12 signed systems. Checking 31,446, 196,240 and 20,932 nonsingular candidate vertices respectively finds no feasible system.

```js
function sextic(N,omit=[]){
const W=N-7,l=[5,4,3,2],rows=[4,3,2,1]; for(const k of omit)rows[k]--; const count=rows.reduce((a,b)=>a+b,0), def=rows.reduce((a,b,i)=>a+b*l[i],0)-W;
let total=0,inter=0,cent=0,examples=[];
function grade(o,D){
 let x=-D[0],R=[[],[],[],[]];
 for(let j=0;j<o.length;j++){
  const k=o[j],n=x+l[k]-1;
  if(n<0||n+1>=N-(k+2))return;
  R[k].push(n);x+=l[k]-D[j+1];
 }
 total++;
 for(let k=0;k<3;k++) if(!omit.includes(k)&&!omit.includes(k+1))for(let j=0;j<R[k+1].length;j++)
   if(R[k+1][j]<R[k][j]||R[k+1][j]>=R[k][j+1])return;
 inter++;
 const means=R.map((a,k)=>omit.includes(k)?null:(12/a.length)*a.reduce((s,t)=>s+t,0)+6*k).filter(a=>a!==null);
 if(Math.max(...means)>=Math.min(...means)+12)return;
 cent++;
 let lo=-Infinity, hi=Infinity;
 for(let k=0;k<3;k++)if(!omit.includes(k)){
   const a=R[k], d=a.length, n=d*d*(d-1), mul=432/n;
   let A=0,B=0;
   for(let i=0;i<d;i++)for(let j=i+1;j<d;j++){ const h=a[j]-a[i]; A+=(h-1)**2; B+=(h+1)**2;}
   lo=Math.max(lo,mul*A+36*k);hi=Math.min(hi,mul*B+36*k);
 }
 if(lo>=hi)return;
 examples.push(R);
}
const D=[];
function material(a,n){if(a.length===count){D.push([...a,n]);return;}for(let i=0;i<=n;i++)material([...a,i],n-i);}
material([],def);
function visit(o){
 if(o.length===count){for(const d of D)grade(o,d);return;}
 for(let k=0;k<4;k++)if(rows[k]){rows[k]--;visit([...o,k]);rows[k]++;}
}
visit([]);
return {N,total,inter,cent,examples};
}
function vertex(bounds,omit=[],insert=[]){
const H=[];
for(let k=0;k<bounds.length;k++)for(let i=0;i<bounds[k].length;i++){
 const n=bounds[k][i],s=(-1)**(k+i+Number(omit.includes(k)&&i>=insert[omit.indexOf(k)]));
 for(const [a,t] of [[n,s],[n+1,-s]]){
  let z=[a**3,a**2,a,1,a**4];
  const coeff=[1,-1,1,-1];
  if(k){
   const minus=(u,v)=>u.map((a,i)=>a-v[i]);
   const diff=(j,x)=>j?minus(diff(j-1,x+1),diff(j-1,x)):[x**3,x**2,x,1,x**4];
   z=diff(k,a);
  }
  H.push(z.map(x=>BigInt(t*x)));
 }
}
function det(A){if(A.length===1)return A[0][0];return A[0].reduce((v,x,j)=>v+(j%2?-x:x)*det(A.slice(1).map(r=>r.filter((_,k)=>j!==k))),0n);}
let ct=0;
for(let i=0;i<H.length;i++)for(let j=i+1;j<H.length;j++)for(let k=j+1;k<H.length;k++)for(let l=k+1;l<H.length;l++){
 const rows=[H[i],H[j],H[k],H[l]];
 let d=det(rows.map(x=>x.slice(0,4)));if(d===0n)continue;ct++;
 let p=Array.from({length:4},(_,u)=>det(rows.map(h=>h.slice(0,4).map((t,j)=>u===j?-h[4]:t))));
 if(d<0n){d=-d;p=p.map(x=>-x);}
 if(H.every(h=>h.slice(0,4).reduce((s,z,j)=>s+z*p[j],h[4]*d)>=0n))return {ct,p:p.map(String),d:String(d)};
}
return {ct};
}

for(const omit of [[],[0],[1],[2],[3],[2,3]]){
 const S=sextic(42,omit);
 let tests=0,checked=0;
 function visit(b,i,path){
  if(i===omit.length){
   const r=vertex(b,omit,path);
   if(r.p)throw Error("feasible cover");
   tests++;checked+=r.ct;return;
  }
  for(let j=0;j<=b[omit[i]].length;j++)visit(b,i+1,[...path,j]);
 }
 for(const b of S.examples)visit(b,0,[]);
 console.log(omit,S.total,S.inter,S.cent,S.examples.length,tests,checked);
}
```

The variance filter rejects the entire previously delicate case where the quartic sign schedule is incomplete, before any vertex search. This concerns polynomial samples; it does not establish that any long actual prime window obeys the hypothesis.
