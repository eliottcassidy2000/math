# Ten pure forbidden pairs need a middle gap of exactly 13,650

In the original width-eight two-block (1,5) stem, the [sharp no-background count is ten disjoint forbidden pairs](https://github.com/eliottcassidy2000/math/blob/95bcf99acfa38a6896192ac139ff7eeb956df3c5/research/gilbreath-no-background-exact-ten-disjoint-forbidden-pairs.md). Its witness used a CRT-scaled stem. **The smallest possible physical middle mark F=C+5K among ten-pair banks is 13,650, with unique prefix parameters C=1,600 and K=2,410.** Both first hits are strict. The lower bound allows alternating arms; full arms suffice to attain it. This optimizes the middle mark, not the largest of the twenty continuation marks.

## Necessary congruences

The prefix has no hole modulo 5 if K is a unit: all five normalized ratios fill that wheel. If K=0 there, the constant gap forces C=0 as well. Thus 10 divides both C and K (both are positive even). Modulo 7, the sole normalized ratio permitting a hole is C/K=2, hence 7 divides F, also when K=0. Modulo 3, the common phase C≡K≠0 forces 3|F. Therefore 210|F. The first strict seam is C<3K, equivalently F/8<K<F/5.

A ten-pair bank must saturate all five local capacities, since they sum to ten. The admissible normalized ratios for those capacities are as follows, applying the **all-transversals** test to the actual prefix holes. The three-pair ratios 8 and 12 agree with the [independent classification](https://github.com/eliottcassidy2000/abstract-structures/blob/dbda4a3fd9f4c26ff508f4f2cc79040bc88164e5/concepts/guarded-computation/gilbreath-fixed-prefix-mixed-three-pair-exact-wheel.md).
```
p   need    both masks permitted       full only
11    1     0,3,5,6                    0,3,5,6
13    2     6,8,11                     8
17    3     8,12                       8,12
19    2     all                        all except 2,9,14
23    2     1,2,13,14                  2
```
The same integer scan on both sets of constraints first finds F=13650 with (C,K)=(1600,2410), normalized ratios (5,8,8,5,2). It examines 2252 candidates through that mark, including the admissible phase modulo 3 and before filtering by the five witness wheels.

## Attainment with full branches and no rescaling

For each prime prescribe the following **letter** residues, two endpoints per pair:
```
mod 11: (1,8)
mod 13: (0,10), (3,7)
mod 17: (0,1), (7,11), (8,10)
mod 19: (0,9), (2,12)
mod 23: (3,13), (5,20)
```
At every witness prime use the neutral letter −C/K for branches assigned elsewhere. For every other prime p≤177 coprime to K, use the neutral letter there too. The only prime divisors of K=2410 in this range are 2 and 5, which also divide C, so all marks vanish modulo them automatically. At 3 the required neutral letter is exactly 2, the full mask. Use CRT to lift to distinct positive letters with every marked gap greater than 2F. At an inactive prime only the prefix's addresses occur; it has holes at 2,3,5,7, and primes greater than 17 cannot be filled by the prefix. At active primes all transversals pass and each assigned pair fails. Primes greater than 177 are ruled out by counting addresses. This preserves the actual numeric stem, without dilating it.

## Exact replay

```js



function commonBank(p,C,only){
 const A=(x)=>((x%p)+p)%p,all=(1n<<BigInt(p))-1n;
 let x=0,S=1n;
 for(let i=0;i<16;i++){x=A(x+C+(i<8?(i&1?0:1):5));S|=1n<<BigInt(x);}
 let M=all^S;if(!M)return [];
 const Q=new Map();
 for(let mask=only?1:0;mask<2;mask++)for(let t=0;t<p;t++){
  let xx=x,V=S;
  for(let i=0;i<8;i++){xx=A(xx+C+(mask||!(i&1)?t:0));V|=1n<<BigInt(xx);}
  let B=all^V;if(B&&!Q.has(B))Q.set(B,[mask,t,B]);
 }
 return [x,M,[...Q.values()]];
}


function find(p,c,k,only){
 const bank=commonBank(p,c,only);if(!bank.length)return null;
 const [,M,Q]=bank,E=[];
 for(let i=0;i<Q.length;i++)for(let j=i+1;j<Q.length;j++)if(!(Q[i][2]&Q[j][2]))E.push([i,j]);
 function go(A,R,H){
  if(A.length===k)return A;
  for(let i=0;i<R.length&&A.length+R.length-i>=k;i++){
   const e=R[i],U=H.flatMap(h=>e.map(j=>h&Q[j][2]));if(U.some(z=>!z))continue;
   const v=go(A.concat([e]),R.slice(i+1).filter(f=>f.every(j=>e.every(k=>Q[j][2]&Q[k][2]))),[...new Set(U)]);
   if(v)return v;
  }
  return null;
 }
 return go([],E,[M]);
}
const P=[[11,1],[13,2],[17,3],[19,2],[23,2]];
function prefix(p,C,K){
 let x=0,S=new Set([0]);for(let i=0;i<16;i++){
  x=(x+(i<8?C+(i%2?0:K):C+5*K))%p;S.add(x);
 }return S.size<p;
}
function ratios(p){return Array.from({length:p},(_,c)=>c).filter(c=>prefix(p,c,1));}
if(ratios(5).length||String(ratios(7))!=="2"||prefix(5,1,0)||prefix(7,1,0))throw Error("small prime");
for(const only of [false,true]){
 const rows=P.map(([p,k])=>Array.from({length:p},(_,c)=>c).filter(c=>find(p,c,k,only)));
 const expect=only?["0,3,5,6","8","8,12","0,1,3,4,5,6,7,8,10,11,12,13,15,16,17,18","2"]:
 ["0,3,5,6","6,8,11","8,12","0,1,2,3,4,5,6,7,8,9,10,11,12,13,14,15,16,17,18","1,2,13,14"];
 if(JSON.stringify(rows.map(String))!==JSON.stringify(expect))throw Error(rows);
 const winners=[];let count=0;
 for(let f=210;f<=13650;f+=210)for(let k=(Math.floor(f/80)+1)*10;5*k<f;k+=10){
  let c=f-5*k;if(k%3===0||c%3!==k%3)continue;count++;
  if(P.every(([p],i)=>k%p&&rows[i].some(r=>(c-r*k)%p===0)))winners.push([c,k,f]);
 }
 if(count!==2252||JSON.stringify(winners)!=="[[1600,2410,13650]]")throw Error(winners);
}
```

This concerns synthetic wheel admissibility, not consecutive primes.
