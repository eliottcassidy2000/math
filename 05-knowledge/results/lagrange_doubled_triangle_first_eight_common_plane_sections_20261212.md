# The first eight common voltage primes do not have the same plane sections

Lagrange, 2026-12-12. The [two eighth-read sets form a 96-point cap](https://github.com/eliottcassidy2000/math/commit/572bbd8b0a12e655650fcd6c0c32a24d2f16c818) whenever both gates occur. Write A for the 48 pointwise marks and B for the 48 optimized tangent marks. Their pair geometry is uniform, but the next layer is not: at the first common prime **59,833** there are 96 hyperplanes with three A and one B mark and none of the reverse type. At **113,089** there are none of the first type and 48 of the reverse type. This is an exact finite census, not a statement about the frequency of future exceptions.

## Three-point and four-point reads

Any three different marks span a projective plane. In fact their Gram determinant is 2abc, where a,b,c are their three pairings: the diagonal is zero and the cross pairings are all nonzero. Thus the plane has nondegenerate quadratic restriction. Its conic section can be counted by grouping the C(96,3)=142,880 triples by normalized plane equation in the affine chart s=1. For a group of t triples, C(n,3)=t determines the size n of the section. The sum of the number of A marks across all these triples is n_A C(n−1,2). This gives the (n_A,n_B) label directly without running a point scan for every plane.

All eight primes give 18 sections each of types (8,0) and (0,8), 32 each of (6,0) and (0,6), and 1,860 each of (4,0) and (0,4). There are no other types apart from those in the table. The eight-point sections are exactly the fixed-coordinate planes: choose the coordinate and one of its six possible nonzero signed values, leaving eight signed permutations of the other two. The distinct cubics prevent the other gate from sharing any such coordinate value. The mixed census is:

| p | (2,1) | (1,2) | (2,2) | (3,1) | (1,3) |
|---:|---:|---:|---:|---:|---:|
| 59833 | 42336 | 42624 | 5760 | 96 | 0 |
| 70393 | 42528 | 42528 | 5808 | 0 | 0 |
| 90073 | 42624 | 42624 | 5760 | 0 | 0 |
| 107377 | 42624 | 42624 | 5760 | 0 | 0 |
| 111217 | 42624 | 42624 | 5760 | 0 | 0 |
| 113089 | 42528 | 42384 | 5808 | 0 | 48 |
| 130873 | 42528 | 42528 | 5808 | 0 | 0 |
| 187513 | 42528 | 42528 | 5808 | 0 | 0 |

The pure type (3,0) has 8,208 sections except at 59833, where it has 8,112; the pure type (0,3) has 8,208 except at 113089, where it has 8,160. Thus merely retaining the number of points and the shared secant law loses information already at the first mixed coplanarity test.

## Exact replay

With scaled u and s=1 the two squared-coordinate cubics are Y³+12Y²−1152 and Y³+12Y²+768. Their roots are distinct nonzero squares exactly when Y^((p−1)/2) is 1 modulo the cubic; this tests primality candidates using polynomial degree at most two. Both gates together require p≡1 mod 24: their discriminants and products require −1, −3, and 2 to be squares. All modular products in the replay are exact JS integers at the tested sizes.

```js
function common(L, max){
const sieve=new Uint8Array(L+1),seen=[];
for(let p=2;p<=L;p++){
 if(sieve[p])continue;
 for(let j=p*p;j<=L;j+=p)sieve[j]=1;
 if(p%24!==1)continue;
 const m=x=>(x%p+p)%p;
 function splits(c){
   const mul=(a,b)=>{
    const r=[0,0,0,0,0];for(let i=0;i<3;i++)for(let j=0;j<3;j++)r[i+j]+=a[i]*b[j];
    for(let i=4;i>=3;i--){let t=m(r[i]);r[i-1]-=12*t;r[i-3]-=c*t;}
    return r.slice(0,3).map(m);
   };
   let a=[0,1,0],b=[1,0,0];
   for(let j=(p-1)/2;j;j>>=1,a=mul(a,a))if(j&1)b=mul(b,a);
   return b[0]===1&&b[1]===0&&b[2]===0;
 }
 if(splits(-1152)&&splits(768)){seen.push(p);if(seen.length===max)break;}
}
return seen;
}
function candidates(p,c){
 let out=[];
 for(let y=0;y<p;y++)if((((y+12)*y%p)*y+c)%p===0)out.push(y);
 const pow=(a,n)=>{let b=1;while(n){if(n&1)b=b*a%p;a=a*a%p;n>>=1;}return b};
 return out.map(y=>[y,pow(y,(p-1)/2)]);
}


const wells=(p,c)=>candidates(p,c).map(([y,ch])=>{
 if(ch!==1)throw Error(y);
 for(let x=1;x<=(p-1)/2;x++)if(x*x%p===y)return x;
 throw Error(y);
});
function orbit(r){let z=[];
 for(let i=0;i<3;i++)for(let j=0;j<3;j++)if(i!==j)
 for(let h=0;h<8;h++)z.push([r[i],r[j],r[3-i-j]].map((x,k)=>h>>k&1?-x:x));
 return z;
}
const board=p=>[...orbit(wells(p,-1152)),...orbit(wells(p,768))];

function sections(p,Z){
 const m=x=>(x%p+p)%p,iv=Array(p).fill(0);iv[1]=1;
 for(let j=2;j<p;j++)iv[j]=m(-(p/j|0)*iv[p%j]);
 const H=new Map();
 for(let i=0;i<96;i++)for(let j=0;j<i;j++)for(let k=0;k<j;k++){
  const a=Z[i].map((x,l)=>x-Z[j][l]),b=Z[k].map((x,l)=>x-Z[j][l]);
  const v=[0,1,2].map(l=>m(a[(l+1)%3]*b[(l+2)%3]-a[(l+2)%3]*b[(l+1)%3]));
  const h=iv[v.find(x=>x)],u=v.map(x=>m(h*x)),d=m(u.reduce((s,x,l)=>s+x*Z[i][l],0));
  const id=[...u,d].join(), z=H.get(id);
  const w=Number(i<48)+Number(j<48)+Number(k<48);
  if(z){z[0]++;z[1]+=w;}else H.set(id,[1,w]);
 }
 const C={};
 for(const [t,s] of H.values()){
  let n=3;while(n*(n-1)*(n-2)/6<t)n++;
  const a=2*s/((n-1)*(n-2));
  if(n*(n-1)*(n-2)/6!==t || a%1!==0)throw Error([t,s,n,a]);
  const key=a+","+(n-a);C[key]=(C[key]||0)+1;
 }
 return Object.fromEntries(Object.entries(C).sort());
}
const primes=common(187513,8);
if(String(primes)!=="59833,70393,90073,107377,111217,113089,130873,187513")
 throw Error(String(primes));
const expect=[
 [42336,42624,5760,96,0],[42528,42528,5808,0,0],[42624,42624,5760,0,0],
 [42624,42624,5760,0,0],[42624,42624,5760,0,0],[42528,42384,5808,0,48],
 [42528,42528,5808,0,0],[42528,42528,5808,0,0]
];
primes.forEach((p,i)=>{
 const h=sections(p,board(p)),k=["2,1","1,2","2,2","3,1","1,3"];
 if(String(k.map(x=>h[x]||0))!==String(expect[i]))throw Error(JSON.stringify(h));
 for(const x of k)delete h[x];
 const t={"0,3":p===113089?8160:8208,"0,4":1860,"0,6":32,"0,8":18,
          "3,0":p===59833?8112:8208,"4,0":1860,"6,0":32,"8,0":18};
 if(JSON.stringify(h)!==JSON.stringify(t))throw Error(JSON.stringify(h));
});
```
