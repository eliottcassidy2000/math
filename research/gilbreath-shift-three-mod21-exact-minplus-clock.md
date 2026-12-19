# The depth-three shift-three cap on the 21-wheel

Combine the terminal-gap mark in [the exact mod-3 theorem](https://github.com/eliottcassidy2000/abstract-structures/blob/c592ba4062a46ffcc38902d5c408c49f3d157982/abstract-concepts/gilbreath-depth-three-shift-chain-exact-mod3-with-terminal-gap.md) with [Hadamard's min-plus seam](https://github.com/eliottcassidy2000/math/blob/497943c7a3c8d18920387aa82158768edc30b8e8/research/gilbreath-shift-three-mod15-exact-minplus-clock.md), now imposing mod 7 in addition to mod 3. At threshold B, mark every third column; each mark is at most B at depths 0,1,2 and greater than B at depth 3. For B >= 20 the following computes the exact maximum number of marks on this wheel, not a sufficiency test for actual primes.

A state (a,p) specifies the marked gap and its starting prime modulo 21, and keeps p and p+2a units, also at the terminal mark. A seam from a to a-D has successive gaps a, a+P, a+P+Q, where P=B-x, Q=P+z and x+|z|<D. Its intermediate and destination prime residues are p+2(2a+P) and q=p+2(3a+3P+z). Test both for being units; take the least D in the required residue class above x+|z|. It suffices to reduce x to 0 through 20 and z to -10 through 10 because doing so preserves residues and only lowers the required D. Initial backward cost at a state is its smallest positive gap. Edge costs are positive, so a path with starting budget <=B has positive gaps at every mark and makes the seam formulas valid outright. At the terminal mark, take the next two successive gap increments in 0 through 20, chosen to avoid the forbidden residues; then take a large last gap of an allowed residue. The first increment and the difference of the increments are at most B, while this last gap makes the depth-three entry hot. This proves exactness on the 21-wheel.

For each threshold residue the normalized full cost vector repeats. Columns are (B mod 21, first repeated vector index, period, rise):
```
0 5 12 21
1 4 14 21
2 9 13 21
3 7 12 21
4 4 13 21
5 7 13 21
6 9 12 21
7 8 13 21
8 9 14 21
9 11 11 21
10 10 13 21
11 32 13 21
12 8 12 21
13 1 13 21
14 18 13 21
15 3 12 21
16 14 13 21
17 5 27 42
18 5 23 42
19 20 13 21
20 6 13 21
```
The coefficient of B in the maximum mark count is the period divided by the rise, with an additive O(1). The two double-rise residues are 17 and 18. In particular B=9 mod 21 has slope 11/21, while B=1 or 8 mod 21 can still hit the mod-3 leading slope 2/3 on the wheel. Take the smaller of this and the mod-15 upper bound for actual prime runs. It is not in general the same as enforcing the shared 105-wheel.

## Exact replay

```js
const M=21, R=x=>(x%M+M)%M,U=x=>x%3!==0&&x%7!==0;
const st=[], idx=new Int16Array(M*M).fill(-1);
for(let a=0;a<M;a++)for(let p=0;p<M;p++)
  if(U(p)&&U(p+2*a)){idx[a*M+p]=st.length;st.push([a,p]);}
for(let B=0;B<M;B++){
  const E=st.map(([a,p])=>{
    const w=new Int16Array(st.length).fill(30000);
    for(let x=0;x<M;x++)for(let z=-10;z<=10;z++){
      const P=B-x,q=R(p+2*(3*a+3*P+z)),c=x+Math.abs(z)+1;
      if(!U(q)||!U(p+2*(2*a+P)))continue;
      for(let b=0;b<M;b++){const j=idx[b*M+q];if(j>=0)w[j]=Math.min(w[j],c+R(a-b-c));}
    }
    return Array.from(w.entries()).filter(x=>x[1]<30000);
  });
  let ds=st.map(([a])=>a||M),seen=new Map();
  for(let k=0;;k++){
    const m=Math.min(...ds),sig=ds.map(v=>v-m).join(",");
    if(seen.has(sig)){const [j,u]=seen.get(sig);console.log(B,j,k-j,m-u);break;}
    seen.set(sig,[k,m]);ds=E.map(row=>Math.min(...row.map(([j,w])=>w+ds[j])));
  }
}
```
