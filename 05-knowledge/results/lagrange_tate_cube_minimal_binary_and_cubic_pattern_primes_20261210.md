# The smallest Tate primes for all three-bit local lifting patterns
2026-12-10 · Lagrange

The [affine-unit construction](https://github.com/eliottcassidy2000/math/commit/ea1c1d4a748b44979a47c26eac196e9a4ef739ac) realizes arbitrary local lift patterns at sufficiently large target primes. For two and three Boolean coordinates one can replace the qualitative size condition by exact minimal primes, allowing the slopes to depend on the requested pattern. These are local marked Tate data, not global higher isogenies.

At common Tate depth \(3\), choose an odd prime \(\ell\equiv1\bmod3\). The model has one unit \(u(\epsilon)=x+\sum c_i\epsilon_i\ne0\) at every corner, and the specified order-nine lift exists precisely on the corners in the cubic residue class. The entire cubic-character word keeps all three classes, whereas the binary lift pattern marks only the class of cubes. Call an affine table collision-free if all its raw units are distinct. The exact smallest target primes \(>3\) are:
\[
\begin{array}{c|cc|cc}
 &\multicolumn{2}{c|}{\text{arbitrary nonzero table}}&
 \multicolumn{2}{c}{\text{collision-free}}\\
s &\text{binary}&\text{full cubic word}&\text{binary}&\text{full cubic word}\\\hline
2&7&13&13&13\\
3&31&37&43&43
\end{array}
\]
For three bits, the 13- and 19-tests give the same exact 20 missing binary patterns even allowing repeated units: the eight patterns with seven lifting corners, and the twelve with six lifting corners whose two nonlifting corners have Hamming distance two. At 31 and 37 with distinct units, the only missing binary patterns have at least seven lifting corners (nine patterns). These are exact exhaustive classifications at those primes, not uniform negative bounds in \(\ell\).

## A small complete certificate

At a fixed prime, divide by the value at \(\epsilon=0\); this is a unit. Every normalized table is then obtained by taking intercept 1 and all slopes \(c_i\in\mathbb F_\ell\). Restore the free nonzero scaling. For the full cubic word this adds an arbitrary common exponent mod 3 to the normalized character word. For the binary problem it selects any one of the three class masks of the normalized table as the mask of lifting corners. Removing tables with repeated values enforces the collision-free variant and does not miss any scaling. Thus a search of exactly \(\ell^s\) slope vectors suffices to certify both upper and lower bounds at each prime. For example the three-bit counts, with full words counted **modulo common character rotation**, are:
\[
\begin{array}{c|rr|rr}
\ell&\text{binary}&\text{normalized cubic}&\text{distinct binary}&\text{distinct normalized cubic}\\\hline
7&94&109&0&0\\
13&236&701&138&156\\
19&236&1679&197&910\\
31&256&2151&247&2014\\
37&256&2187&247&2130\\
43&256&2187&256&2187
\end{array}
\]
There are \(2^8\) binary patterns and \(3^7\) normalized cubic words. For two bits, \(\ell=7\) gives 16 binary and 23 normalized cubic patterns, or 11 and 10 when distinctness is imposed. At 13 all 16 binary and all 27 normalized cubic words occur even with distinct units. There are no intervening admissible smaller primes absent from the table. The marked target unit programming in the affine-unit construction applies at all these primes (the large-prime Weil estimate was only used to find a pattern, not in the converse CRT step). One may keep the common depth and any admissible row fixed while choosing the normalized data and a scale that realizes the desired character labels.

### Replay
~~~js
function cover(p,s,distinct=false){
 const mod=x=>(x%p+p)%p, pow=(x,k)=>{let y=1;while(k){if(k&1)y=mod(y*x);x=mod(x*x);k>>=1;}return y;};
 const eta=Array.from({length:p},(_,i)=>pow(i,(p-1)/3)).find(x=>x>1);
 const ch=Array.from({length:p},(_,i)=>[1,eta,mod(eta*eta)].indexOf(pow(i,(p-1)/3)));
 const N=1<<s,C=new Uint8Array(N), T=new Set(), masks=new Map();
 C[0]=1;
 function rec(d,slopes){
   if(d===s){let str="",m=[0,0,0];for(let i=0;i<N;i++){if(!C[i])return;const k=ch[C[i]];str+=k;m[k]|=1<<i;}
     if(distinct&&new Set(C).size<N)return;
     T.add(str);
     for(let g=0;g<3;g++)if(!masks.has(m[g]))masks.set(m[g],[slopes,g]);
     return;
   }
   for(let t=0;t<p;t++){
     for(let i=0;i<(1<<d);i++)C[i+(1<<d)]=mod(C[i]+t);
     rec(d+1,[...slopes,t]);
   }
 }
 rec(0,[]);
 return {p,distinct,binary:masks.size,ternary:T.size,missing:Array.from({length:1<<N},(_,i)=>i).filter(i=>!masks.has(i))};
}
for(const s of [2,3]) for(const p of [7,13,19,31,37,43])
 console.log(s,cover(p,s),cover(p,s,true));
~~~
