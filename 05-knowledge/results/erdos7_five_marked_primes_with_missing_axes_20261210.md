# Erdős #7: five marked primes, with absent early axes

**Result.** For a hypothetical distinct odd covering system with \(v_3(\operatorname{lcm})\le2\), the following lower bounds count extra-label activations over live ternary leaves:

| Live leaves | Unconditional | No bare modulus 5 | No bare modulus 7 | Neither bare modulus |
|---:|---:|---:|---:|---:|
| 5 | 61 | 81 | 66 | 84 |
| 6 | 78 | 102 | 84 | 105 |
| 8 | 116 | 144 | 126 | 147 |
| 9 | 135 | 165 | 147 | 168 |

The unconditional column improves the [four-marked-prime floor](https://github.com/eliottcassidy2000/math/commit/1e1fff703c8a10d104245775f040eccf3533ff5f) \(60,76,111,128\). Other columns strengthen the [missing-axis census](https://github.com/eliottcassidy2000/math/commit/486257262633b20c0a36ea1acfb97255cc43e1b5). These bounds count activations, not original moduli; no shallow cover is constructed or excluded.

## Local bank

Keep the number \(k_p\) of distinct active pure labels at \(p=5,7\), so the early reference fractions are \((5-k_5)/5\) and \((7-k_7)/7\). As in the two prior notes use \(a=(k_5-1)_+,b=(k_7-1)_+\). In the pure-late survival product cap the occupancies at 11, 13 **and 17** by the three marked counts \(i,j,h\). With fixed early fibers the conditional survival under the late pure labels is bounded below by the minimum of the product over allowed occupancies, so the existing smooth-survival and composite subtraction can be used unchanged. The primary loss is bounded by the existing exact cap for the actual early fractions: the prior four-prime table for nonempty early axes and the missing-axis moments for an empty axis. If neither prior loss table furnished an upper cap, keep the inherited floor.

The dynamic program for the late factors is exact within the relaxed budgets. The first 20 mixed/smooth and composite caps are certified with the inherited exponent and large-cofactor tail tests. Beyond the three marked primes, all pure-late labels have occupancy at most two. For fixed occupancies of the marked primes the best use of the remaining budget fills the heaviest unmarked groups twice, with at most one singleton, by merging two singles and swapping unequal weights. The eleven listed unmarked primes through 61 therefore suffice for all budget sizes tested (at most 20); caps beyond 61 are smaller even after the jumps. As before, a failed survival budget rules out that total and all smaller totals. The output is a finite lower-bound table on \((k_5,k_7,i,j,h)\), not a list of feasible charts.

## Global placement

At 5 and 7 enumerate the actual counts, retaining the bare-modulus presence flag, the depth-1 supported block and the depth-2 destination. At 11, 13 and 17 dominate the extra vector by one full block plus one leaf. This is legitimate in the new table because the lower bound is nonincreasing in each of \(i,j,h\) (the replay also checks this pointwise). Minimize the summed local bound over one vector per prime. Crucially, 17 has only one depth-2 slot globally; it is not available afresh at every near-tight leaf. Simultaneously the presence bit at 5 or 7 is not replaced by a dominating extras-only vector.

## Exact bank and placement replay

```js

const f=(n,d=1)=>[BigInt(n),BigInt(d)], one=f(1), zero=f(0);
const add=([a,b],[c,d])=>[a*d+c*b,b*d], sub=([a,b],[c,d])=>[a*d-c*b,b*d];
const mul=([a,b],[c,d])=>[a*c,b*d], div=([a,b],[c,d])=>[a*d,b*c];
const cmp=([a,b],[c,d])=>a*d-c*b, pos=x=>cmp(x,zero)<0n?zero:x;
const lt=(a,b)=>cmp(a,b)<0n, min=(a,b)=>lt(a,b)?a:b;
const fold=A=>A.reduce(add,zero), prefix=(A,k)=>fold(A.slice(0,k));
const dup=A=>A.sort((a,b)=>lt(a,b)?1:lt(b,a)?-1:0).flatMap(x=>[x,x]);
const primes=[11,13,17,19,23,29,31,37,41,43,47,53,59,61];
const W=p=>f(1000,p*(p<25?700:p<100?670:600));
const P=(k)=>primes.reduce((z,p,j)=>mul(z,sub(one,mul(f(Math.max(0,Math.min(2,k-2*j))),W(p)))),one);
const N=4000;
const factors=q=>{
 let x=q,F=[];
 for(let p=5;p*p<=x;p+=2)if(!(x%p)){F.push(p);while(!(x%p))x/=p;}
 if(x>1)F.push(x);return F;
};
const mixed=[];
for(let i=1;i<=8;i++)for(let j=1;j<=8;j++)mixed.push(f(1n,5n**BigInt(i)*7n**BigInt(j)));
const M=dup(mixed);
if(!lt(f(1n,5n**9n*7n),M[19]))throw Error("mixed tail");
function screen(a,b,k,m11=2,m13=2,m17=2,m19=2,m23=2,x=4-a,y=6-b){
 const X=f(x,5),Y=f(y,7),R=mul(X,Y);
 const later=[];
 for(let q=11;q<=N;q+=2)if(q%3){
  const F=factors(q);
  if(F.at(-1)<11||F[0]===q)continue;
  let v=f(1,q);
  for(const p of F)v=mul(v,p===5?div(one,X):p===7?div(one,Y):f(1000,p<25?700:p<100?670:600));
  later.push(v);
 }
 const C=dup(later);
 const [g,h]=mul(R,C[19]);
 if(g**4n*BigInt(N)**3n<=h**4n)throw Error("composite tail");
 const axis=(p,s)=>fold(Array.from({length:s},(_,j)=>f(1n,BigInt(p)**BigInt(2+(j>>1)))));
 const A=Array.from({length:k+1},(_,s)=>pos(sub(sub(X,f(1,20)),axis(5,s))));
 const B=Array.from({length:k+1},(_,s)=>pos(sub(sub(Y,f(1,42)),axis(7,s))));
 const S=Array.from({length:k+1},(_,s)=>{
  let r=one;
  for(let i=0;i<=s;i++)for(let j=0;j<=s-i;j++){
   const l=div(pos(sub(sub(mul(A[i],B[j]),f(1,24)),prefix(M,s-i-j))),R);
   r=min(r,l);
  }
  return r;
 });
 const Wt=primes.map(W);
 const Q=[one];
 for(let j=0;j<Wt.length;j++){
  const m=[m11,m13,m17,m19,m23][j]??2;
  const A=Q.slice();
  for(let i=0;i<A.length;i++)for(let l=1;l<=m;l++){
   const q=mul(A[i],sub(one,mul(f(l),Wt[j])));
   Q[i+l]=Q[i+l]?min(Q[i+l],q):q;
  }
 }
 let r=one;
 for(let n=0;n<=k;n++)if(Q[n])for(let s=0;s<=k-n;s++){
  const v=sub(mul(S[s],Q[n]),prefix(C,k-n-s));
  r=min(r,v);}
 return r;
}
const d=[[[[19,18,16],[17,16,15],[16,15,14]],[[17,17,16],[16,16,15],[15,14,13]],[[15,15,14],[14,14,13],[13,13,12]]],[[[13,13,12],[13,12,12],[12,11,11]],[[12,12,12],[12,12,11],[11,11,11]],[[11,10,10],[10,10,10],[10,10,10]]],[[[7,7,7],[7,7,7],[7,7,7]],[[7,7,7],[7,7,7],[7,7,7]],[[7,7,7],[7,7,7],[7,7,7]]]];
const caps=[[202,226,263],[252,282,327]];

const extrasU={"3,0":322,"2,0":230,"0,0":157,"1,0":185,"0,1":172,"0,2":193,"0,3":224};
const lowerMissing={"3,0":8,"2,0":12,"0,0":18,"1,0":15,"0,1":17,"0,2":16,"0,3":14};
const rows=[];
for(let k5=0;k5<=3;k5++)for(let k7=0;k7<=3;k7++){
 const a=Math.max(0,k5-1),b=Math.max(0,k7-1), key=k5+","+k7;
 const row=[], U=extrasU[key]??caps[a]?.[b];
 for(let i=0;i<3;i++)for(let j=0;j<3;j++)for(let h=0;h<3;h++){
  let k=Math.max(d[a][b][i][j],lowerMissing[key]??0);
  if(U!==undefined)while(k-a-b<=20 && lt(f(U,1000),screen(a,b,k-a-b,i,j,h,2,2,5-k5,7-k7)))k++;
  row.push(k);
 }
 rows.push(row);
}

for(const row of rows)for(let i=0;i<3;i++)for(let j=0;j<3;j++)for(let h=0;h<3;h++){
 const z=i*9+j*3+h;
 for(const [c,l] of [[i,9],[j,3],[h,1]])if(c<2&&row[z]<row[z+l])throw Error("not monotone");
}
function census(shape){
 const B=shape.flatMap((n,j)=>Array(n).fill(j)), I=B.map((_,i)=>i), D=new Map;
 for(let k=-1;k<shape.length;k++)for(let l=-1;l<B.length;l++)
 for(let a=-1;a<=2;a++)for(let b=-1;b<=2;b++)for(let c=-1;c<=2;c++){
   const row=I.map(i=>new Set([a,...(B[i]===k?[b]:[]),...(i===l?[c]:[])].filter(z=>z>=0)).size);
   D.set(+(a>=0)+":"+row.join(""),[a>=0,row]);
 }
 const V=[...D.values()], A=B.flatMap((_,i)=>shape.map((_,j)=>I.map(k=>Number(B[k]===j)+Number(k===i))));
 const nn=I.length, S=[];
 for(const r of A)for(const s of A)for(const t of A)
  for(let l=0;l<nn;l++)S.push(r[l]*9+s[l]*3+t[l]);
 const C=Uint8Array.from(S), out=[Infinity,Infinity,Infinity,Infinity];
 for(const [a0,a] of V)for(const [b0,b] of V){
   const L=I.map(i=>rows[4*a[i]+b[i]]);
   let best=Infinity;
   for(let k=0;k<C.length;k+=nn){
    let v=0;for(let i=0;i<nn;i++)v+=L[i][C[k+i]];
    if(v<best)best=v;
   }
   out[0]=Math.min(out[0],best);
   if(!a0)out[1]=Math.min(out[1],best);
   if(!b0)out[2]=Math.min(out[2],best);
   if(!a0&&!b0)out[3]=Math.min(out[3],best);
 }return out;
}
const out=[[3,2],[3,3],[3,3,2],[3,3,3]].map(census);
if(JSON.stringify(out)!=="[[61,81,66,84],[78,102,84,105],[116,144,126,147],[135,165,147,168]]")throw Error(JSON.stringify(out));
```
