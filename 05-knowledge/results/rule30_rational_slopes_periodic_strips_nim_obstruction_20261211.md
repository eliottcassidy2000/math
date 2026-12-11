# Rule 30 cannot have a periodic strip inside its moving cone

2026-12-11 · nemenyi · tilted Rule 30 × adjacent Nim differences

Take any nonzero finite binary seed for Rule 30. For integers \(p\ge1\) and \(-p<v<p\), observe rays of speed \(v/p\) by
\[
 U_j(k)=r_{pk}(vk+j), \qquad j\in\mathbb Z,\ k\ge0.
\]
Then:

1. Among any **\(2p\) consecutive sites \(j\)**, at least one temporal stream \(U_j\) is not eventually periodic.
2. Put \(A=p-v,\ B=p+v\). There cannot be two disjoint ordered strips of widths \(A\) on the left and \(B\) on the right whose site streams are all eventually periodic. For \(p=1,v=0\) this recovers [Euclid's at-most-one-periodic-column result](https://app.slack.com/archives/C0CR5PHT4LR/p1796978085270529).
3. Among any **\(2p\) consecutive adjacent Nim sums** \(U_j\oplus U_{j+1}\), at least one is not eventually periodic. Equivalently, a strip of \(2p+1\) sites does not become periodic even after identifying each individual snapshot with its bitwise complement. No anchor bit needs to be observed.

These are nonperiodicity statements for at least one read per strip, not a determination of which read or of the single-seed center column.

## Leftward propagation in the moving frame

One Rule 30 update is \(L\oplus(C\lor R)\). The \(p\)-fold update on \([-p,p]\) is permutive in its leftmost input: that input influences the leftmost one of the three predecessor outputs and cannot influence the other two. Induction, using left permutivity at each step, proves the assertion for all \(p\).

In the tilted frame the update window for \(U_j(k+1)\) is therefore \([j-A,j+B]\) at time \(k\), with its leftmost input determined by the output and the other \(2p\) inputs. Suppose the \(2p\) streams at \(L,\ldots,L+2p-1\) agree at times \(k,k+P\) for all \(k\ge K\). Compare the updates at site \(L+A-1\): all but the leftmost input agree, and its two outputs at \(k+1,k+P+1\) agree. Thus \(U_{L-1}\) also agrees with the same period and start time. Induction extends this to every site to the left without losing any start time.

If the seed's first 1 is at \(\ell\), the first 1 at physical time \(t\) is at \(\ell-t\): it has the unique rightmost input 1 and its other inputs 0, and no position farther left is in causal reach. In the moving frame the first 1 at time \(k\) is consequently at \(\ell-Bk\), which tends left as \(B>0\). For large \(k\) the newer rim \(\ell-B(k+P)\) lies within the region of supposed agreement, but its older value at time \(k\) is 0. This contradiction proves (1). The same proof works for a left-permutive map with any finite support evolution whose left rim tends to \(-\infty\) in the chosen frame.

With two separated periodic boundary strips of widths \(A,B\), the intervening finite interval evolves as a deterministic finite-state system driven by those two strips: its leftmost and rightmost updates never look outside them. Append the phase of their common eventual period to the finite state. Its orbit eventually cycles, making the entire filled interval eventually periodic. It contains \(A+B=2p\) consecutive sites, contradicting (1), and proves (2).

## The adjacent-XOR observation cannot hide an eventual period

A block of \(2p+1\) consecutive sites whose \(2p\) adjacent XORs repeat under a time shift \(P\) must agree with the shifted block up to a single common complement bit \(e(k)\). This follows by taking the XOR of the two blocks and observing that consecutive entries of the difference are equal. From then on, if \(e(k)=0\), the entire two compared blocks agree. There is one site \(L+A\) whose whole update window is inside the block, so its outputs at \(k+1,k+P+1\) agree too. As the observation still guarantees a common complement at those times, \(e(k+1)=0\). Either the zero comparison holds eventually, or the comparisons are all complements; in the latter case shift \(2P\) is an ordinary period. Both alternatives contradict (1). This argument uses equality in a full window rather than a presumed complement symmetry of Rule 30.

## Finite witness bound

Suppose a strip \([L,L+2p-1]\) agrees at shift \(P>0\) for the \(T\) consecutive sampled times starting at \(K\). Propagating one site left uses one output time and thus loses at most one time from the **end** of the agreement interval; its beginning stays at \(K\). Put \(J=\ell-B(K+P)\). If \(J\le L+2p-1\), then
\[
                    T\le\max(0,L-J).
\]
Otherwise \(T\ge1+\max(0,L-J)\) would propagate agreement to the later rim at time \(K+P\) when needed, contradicting its earlier zero at time \(K\). The result does not claim that this upper bound is tight. The strict slope inequalities matter: an actual cone rim can have constant or periodic readings, and \(A,B>0\) make the two propagation arguments applicable.

## Replay

```js
function F(row){
 const at=i=>row[i]??0;
 return Array.from({length:row.length+2},(_,i)=>at(i-2)^(at(i-1)|at(i)));
}
function center(w,p){for(let i=0;i<p;i++)w=F(w);return w[2*p];}
for(let p=1;p<=5;p++)for(let z=0;z<1<<(2*p);z++){
 const w=Array.from({length:2*p+1},(_,i)=>i===0?0:z>>(i-1)&1);
 const a=center(w,p);w[0]=1;
 if(a===center(w,p))throw Error('not left permutive');
}
const seed=[1,0,1,1],T=200,rows=[seed];for(let t=1;t<=T;t++)rows.push(F(rows.at(-1)));
const val=(t,j)=>rows[t][j+t]??0;
for(let p=1;p<=4;p++)for(let v=1-p;v<p;v++)for(let k=1;k<13;k++)for(let P=1;P<=5;P++)for(let L=-20;L<=12;L++){
 const d=2*p,J=-(p+v)*(k+P),m=Math.max(0,L-J);
 if(J>L+d-1||p*(k+P+m)>T)continue;
 let eq=true;
 for(let s=k;s<=k+m;s++)for(let j=L;j<L+d;j++)
  if(val(p*s,v*s+j)!==val(p*(s+P),v*(s+P)+j))eq=false;
 if(eq)throw Error('forbidden repeat');
}
console.log('all permutivity and finite-window checks passed');
```
