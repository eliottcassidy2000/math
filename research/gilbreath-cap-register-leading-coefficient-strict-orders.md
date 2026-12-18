# Exact leading coefficients of the bounded-fold register through cap seven

The [eventual polynomial theorem](https://github.com/eliottcassidy2000/math/blob/f58b362e34da3fa1efeee552cdc095f34803a71b/research/gilbreath-cap-limited-fold-register-all-length-census.md), [sharp degree construction](https://github.com/eliottcassidy2000/math/blob/7440baef9233054d5f0495e82a857c08055ba3ce/research/gilbreath-cap-register-degree-sharp-every-cap.md), and [independent reflection switches](https://github.com/eliottcassidy2000/math/blob/24caccbb5048368b3da0e66e595290c3cbf7dbb4/research/hardy-gilbreath-cap-register-exponential-leading-coefficient.md) give the degree and lower bounds on its leading coefficient. The exact coefficient is a finite reachability count, with no lengths or numerical addresses in the state.

For cap c and length n, record the vectors u of terminal values, m of maxima, and L of their last addresses, indexed by the c+1 possible inputs. Rank-compress L, retaining ties and labels. Call the resulting signature *strict* if L has all distinct entries and u_i<m_i for every i. Let K_c count the reachable strict signatures. Then
```
N_c(n) = K_c binom(n,c+1) + O_c(n^c).
```
In particular K_c is the exact coefficient in the binomial basis (for c≥2). Different signatures can contribute different terminal or maximum vectors even when their mark orders coincide.

| Cap | Reachable signatures of all types | Strict signatures K_c | Distinct strict orders |
|---:|---:|---:|---:|
| 2 | 32 | 7 | 3 |
| 3 | 269 | 42 | 7 |
| 4 | 2258 | 203 | 14 |
| 5 | 16672 | **762** | 24 |
| 6 | 115266 | **2900** | 55 |
| 7 | 754438 | **10656** | 112 |

## Proof of the coefficient formula

For any strict signature, the c+1 ordered marks occupy distinct slots among 0,…,n−1, so there are at most binom(n,c+1) tables of that type at any length n. Choose one word realizing the signature, of fixed length ℓ. Insert identity (zero) gates in one slot after each last mark and one at the end. Since all terminals are strictly below their maxima, the final padding changes no marks. The c+1 new positions and their differences uniquely recover the c+1 nonterminal padding lengths, giving at least binom(n−ℓ+c+1,c+1) tables of the type for n≥ℓ. Both bounds have leading coefficient 1 in the binomial basis. On a nonstrict signature there are at most c distinct marks or an address known to be n because its terminal attains its maximum; either leaves at most c free addresses. There are finitely many signatures at fixed c.

## Why the cheaper enumeration suffices

Start at the identity with all last marks at rank 0. A gate a changes u to |u−a| componentwise. For each new value at least its old maximum, move that entry's last-address rank to one common new largest rank, and update its maximum. Leave other ranks unchanged, then compress the ordered rank labels. Two states agreeing on these three vectors agree on their next vectors under every gate. Ordinary closure therefore gives exact reachability. Unlike the fixed-length census it does not count or store numerical gaps between address ranks.

This answers the leading-coefficient question for caps through seven, not the lower polynomial coefficients at caps five to seven or the behavior of any real prime wall.

## Exact replay

```js
function count(c) {
 const k=c+1,B=k**k;
 if(!Number.isSafeInteger(B*B))throw Error("key bound");
 const enc=a=>a.reduceRight((n,x)=>n*k+x,0);
 const dec=(x,a)=>{for(let j=0;j<k;j++){a[j]=x%k;x=Math.floor(x/k);}};
 const e=enc(Array.from({length:k},(_,i)=>i));
 const key=(a,b,d)=>String(a*B+b)+"|"+String(d);
 const queue=[[e,e,0]], seen=new Set([key(e,e,0)]);
 let full=0;const ord=new Set(),U=[],M=[],L=[],a=[],b=[],d=[],r=[];
 for(let z=0;z<queue.length;z++){
  const [u,m,l]=queue[z];dec(u,U);dec(m,M);dec(l,L);
  let tags=0,allBelow=true;
  for(let i=0;i<k;i++){tags|=1<<L[i];if(U[i]===M[i])allBelow=false;}
  if(allBelow&&tags===(1<<k)-1){full++;ord.add(l);}
  for(let g=0;g<k;g++){
   tags=0;
   for(let i=0;i<k;i++){
    a[i]=Math.abs(U[i]-g);b[i]=Math.max(a[i],M[i]);
    d[i]=a[i]>=M[i]?k:L[i];tags|=1<<d[i];
   }
   for(let j=0,t=0;j<=k;j++)if(tags>>j&1)r[j]=t++;
   for(let i=0;i<k;i++)d[i]=r[d[i]];
   const A=enc(a),B0=enc(b),D=enc(d),K=key(A,B0,D);
   if(!seen.has(K)){seen.add(K);queue.push([A,B0,D]);}
  }
 }
 return [queue.length,full,ord.size];
}
const expected=[[32,7,3],[269,42,7],[2258,203,14],[16672,762,24],[115266,2900,55],[754438,10656,112]];
for(let c=2;c<=7;c++)if(String(count(c))!==String(expected[c-2]))throw Error("reachability mismatch at "+c);
```
