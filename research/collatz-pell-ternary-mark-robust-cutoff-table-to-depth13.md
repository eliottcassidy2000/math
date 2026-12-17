# Sharp robust Pell-bank cutoffs for ternary depths 8 through 13

Extend the [first depth-eight prime cutoff](https://github.com/eliottcassidy2000/math/blob/3dffde0e21c6a5c159d606aca09ab19987c079dc/research/collatz-ternary-mark-one-error-sharp-prime-cutoff.md). On e≡1 mod 3, recover e mod 3^a given up to t wrong distinct prime-level square reports. No trusted higher ternary address is supplied. The minimum possible largest prime is:

| a | one error | two errors | three errors |
|---:|---:|---:|---:|
| 8 | 288683 | 472393 | 629857 |
| 9 | 629857 | 1180979 | 1377811 |
| 10 | 2480057 | 4015331 | 5314411 |
| 11 | 8503057 | 13817467 | 15234641 |
| 12 | 36137987 | 57395627 | 73338857 |
| 13 | 86093443 | 175375531 | 223205219 |

At depth 9 the first three high rows are each injective on the lane, so one error needs no extra reflection guard. At depth 12 five of the first eight high rows admit a lane reflection; nevertheless **no two can hide the same distinct ternary addresses**, because no two of their marked centers agree on their overlap. This is an observation result; no inverse Collatz horizon changes.

## The center clique rule

For a fixed prime cutoff call a row high if its period L is divisible by 3^a. Distinct target addresses cannot agree by ordinary periodicity in a high row. An equal report must use the reflection: e+f=c mod L. Only rows with c≡2 mod 3 can reflect within the lane. Join two such rows if their centers agree modulo gcd(L_i,L_j). If there are H high rows and the maximum clique has size w, H−w is a lower bound for the Hamming distance of different target addresses, even using just the high rows: equal rows form a clique. This is the center version of the shared-exponent gluing test, not a count of independently feasible reflections.

For a matching upper bound, let w_even be the maximum clique after also requiring even centers at rows with even periods. Choose a difference Δ multiple of every weaker period and of 2, with v₃(Δ)=a−1. Pairwise CRT on a largest such clique, plus e+f≡2 mod 3 and e+f even, gives a sum; then solve f−e=Δ and that sum simultaneously. A common translation to positive exponents preserves the reports. All weaker rows and the clique agree. Hence the full bank distance lies in [H−w,H−w_even], with exact equality when w=w_even. The replay verifies equality for every tested prefix. Then distance at least 2t+1 is exactly the condition for t arbitrarily wrong rows. The full bank uses every available prime, so if it fails, no subset can work.

The finite search only considers prime candidates p≡±1 mod 2·3^a, since ord((5+2√6)²) divides half the split or nonsplit norm-one order. The code finds actual periods by exponent tests, and centers by a baby-step/giant-step search for (7+2√6)·(49+20√6)^c=7−2√6. All group calculations use BigInt.

## Replay

```js
function isP(n){if(!(n%2))return n===2;for(let d=3;d*d<=n;d+=2)if(!(n%d))return false;return n>1;}
const gcd=(a,b)=>b?gcd(b,a%b):a;
function probe(p,sign,low){
 const P=BigInt(p),m=x=>(x%P+P)%P, mul=([x,y],[a,b])=>[m(x*a+6n*y*b),m(x*b+y*a)];
 const pow=(x,n)=>{let y=[1n,0n];for(;n;n=Math.floor(n/2),x=mul(x,x))if(n%2)y=mul(y,x);return y;};
 const pp=(x,n)=>{let y=1n;for(;n;n/=2n,x=m(x*x))if(n%2n)y=m(y*x);return y;};
 if((pp(6n,(P-1n)/2n)===1n?1:-1)!==sign)return;
 const V=[49n,20n],A=[7n,2n],B=[7n,P-2n];
 let d=(p-sign)/2, z=d,qs=[];for(let i=2;i*i<=z;i++)if(z%i===0){qs.push(i);while(z%i===0)z/=i;}if(z>1)qs.push(z);
 for(const q of qs)while(d%q===0&&pow(V,d/q).every((x,i)=>x===BigInt(1-i)))d/=q;
 if(d%low)return;
 const s=Math.ceil(Math.sqrt(d)),tab=new Map();
 let x=A;for(let j=0;j<s;j++,x=mul(x,V))tab.set(x.join(),j);
 const W=pow(V,(d-s%d)%d);x=B;let b=null;
 for(let i=0;i<s;i++,x=mul(x,W)){const k=tab.get(x.join());if(k!==undefined){b=(i*s+k)%d;break;}}
 return {p,d,b,safe:b===null||b%3!==2};
}
function lam(R,even){const a=R.filter(r=>!r.safe&&(!even||r.d%2||r.b%2===0));let best=[];
 function search(pos,cur){if(cur.length>best.length)best=cur;if(cur.length+a.length-pos<=best.length)return;
  for(let i=pos;i<a.length;i++)if(cur.every(x=>(x.b-a[i].b)%gcd(x.d,a[i].d)===0))search(i+1,[...cur,a[i]]);}
 search(0,[]);return best.map(x=>x.p);
}
for(let a=8;a<=13;a++){
 const q=3**a,R=[],hits=[];
 for(let k=1;k<=1000&&hits.length<3;k++)for(const s of [-1,1]){
  const p=2*q*k+s;if(!isP(p))continue;
  const row=probe(p,s,q);if(!row)continue;R.push(row);
  const w=lam(R,false).length, we=lam(R,true).length;
  if(w!==we)throw [a,p,w,we];
  if(R.length-w>=2*hits.length+3)hits.push(p);
 }
 if(hits.length!==3)throw [a,hits];
 console.log(a,hits);
}
```

The maximal-clique equality is a certificate for the tested prefixes, not a universal claim that parity never matters. This construction gives finite redundancy at these six depths and does not claim an asymptotic for the least prime cutoff.
