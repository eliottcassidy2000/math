# A robust seam test for the four-scan Gilbreath cube kernel

Fermat's [midpoint step](https://github.com/eliottcassidy2000/math/blob/62aad77818a9bb9eb8ed3073615f5d538f3727ab/research/gilbreath-four-cube-scan-no-uniform-hamming-stability.md) is far in raw bit distance from four zero scans, despite a vanishing fraction of odd cube faces. There is a different bank with the **same exact kernel** whose failure count is comparable to physical repair cost. It replaces the cube checks, not the prime arithmetic they were intended to measure.

Take P=2^m≥16 and raw half-gap parity bits x_0,…,x_(2P+2). Put t_i=x_i XOR x_(i+P) for 0≤i≤P+2. [Hardy's exact target](https://github.com/eliottcassidy2000/math/blob/ef9c1fb8c9ef975a1b1ea5e01f8b24bc9c155ab9/research/hardy-gilbreath-sliding-cube-scan-sharp-periodicity.md) is that t is 8-periodic with an even period word. Write D for the minimum number of raw bit flips achieving this. View the first P delayed bits as M=P/8 rows of width 8. Given a graph G on the row labels with maximal degree d and edge expansion h>0 (each set S with |S|≤M/2 has ≥h|S| crossing edges), use these tests:

- For each graph edge and each column, compare the corresponding two delayed bits. Let E count disagreements. A test reads at most four raw bits.
- Let O be the number of odd rows. Each parity test reads at most 16 raw bits.
- Let H count the three seam checks t_(P+i)≠t_i for i=0,1,2. Each reads just x_i XOR x_(2P+i), because the middle bit cancels.

Then
```
D ≤ (7/4) E/h + O + H,             E+O+H ≤ (d+2)D.
```
Thus choosing a fixed bounded-degree, positive-expansion G on M rows yields O(P) checks and constant-factor comparison between the total failed fraction and the normalized physical edit distance D/(2P+3). This is a deterministic test on a supplied tape.

## Proof, including the overlapping raw tail

Choose a majority bit in each of the eight columns. Let m_j be each minority count and T=sum_j m_j. Expansion gives T≤E/h. If the majority word is even, its core repair costs T. If it is odd, at least M−O rows have parity opposite to the majority word, so M−O≤T. Change the majority bit in a column with largest minority; the cost increase is M−2 max m_j. Thus the even-word cost in the core is at most O+2T−2 max m_j≤O+(7/4)T in this case too.

For any prescribed even word b, each core delayed error costs one raw flip on the disjoint physical pairs. Of those pairs, three continue to two-edge paths. If both edge marks disagree with b, flipping the middle raw bit repairs both; if only one disagrees, flip its free endpoint. The exact extra charge beyond the core error count is one for each i<3 with t_i=b_i and t_(P+i)≠t_i. It is at most H; this accounts for the overlap without paying a constant error floor. Conversely a physical raw flip changes at most one core delayed bit, and hence at most d edge checks and one row parity check. It changes at most one seam check because the seam check ignores the middle bit. All these checks vanish on the target, so the reverse bound follows.

As a concrete bounded-degree choice, when M is a square use the 8-regular Margulis–Gabber–Galil multigraph. Its gap is at least 8−5√2, giving h≥(8−5√2)/2 by the spectral cut identity. For nonsquare dyadic M use the Cartesian product of the square case on M/2 rows with K₂; the gap is the smaller of the original gap and 2. Loops never disagree and repeated edges can be counted with multiplicity. See [Gabber–Galil](https://doi.org/10.1016/0022-0000(81)90040-4) and the [formalized spectral bound](https://isa-afp.org/browser_info/current/AFP/Expander_Graphs/Expander_Graphs_MGG.html).

Long comparisons are necessary for this particular type of robust bank. On the midpoint step, D=P/2, all rows are even, and H=3. If all within-column comparisons of a degree-d bank span at most R core addresses in the original tape order, only edges near the midpoint can disagree, at most dR by counting their lower-half endpoints. Thus bounded d and R=o(P) cannot give a uniform comparison to D. The robust statement does not follow from the small-face fraction alone.

## Explicit hypercube variant and a rolling actual-prime test

Use the binary hypercube on the M row labels instead, so h≥1 and d=log₂M. The expansion follows by splitting into two halves: apply induction within both halves and count at least the difference of their set sizes on the matching between the halves. This variant has O(P log P) checks but lets all endpoint scores through a prime cutoff be computed in O(N log P) operations on a length-N tape. For each direction l=8·2^j, compare y_i=t_i XOR t_(i+l). At starting index a, take blocks of l consecutive y's repeated every 2l through length P. When a advances one, use the difference of the two arithmetic-progression sums beginning a+l and a, each truncated at a+P. Suffix sums at stride 2l give this update in constant time per direction; row parity uses a stride-8 suffix sum.

| Width P | Eligible four-scan runs | Least E+O+H | Total checks | First ending prime attaining least |
|---:|---:|---:|---:|---:|
| 1,024 | 76,446 | 1,742 | 3,715 | 238,079 |
| 8,192 | 62,110 | 20,581 | 41,987 | 377,123 |
| 32,768 | 12,958 | 99,663 | 200,707 | 884,111 |

This is a finite check on all eligible consecutive-odd-prime windows through 1,000,000, not a uniform correlation estimate. New long edge checks have different correlations from the original cube checks.

Archive mechanisms used: [local edits versus supported reads](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/local-update-global-read/README.md) for bounded incidence, [guarded seam computations](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/guarded-computation/README.md) for the separate overlapping path, and [the missing joint parity component](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/hidden-mixed-direction/README.md) for why column agreement alone would leave an odd period word.

## Replay

The code checks 15,600 window scores against direct edge and row checks and all 128 target period words, then sieves actual consecutive odd primes.

```js
function pop(n){let k=0;while(n){n&=n-1;k++;}return k;}
function costs(t,P,a){
 const O=Array(8).fill(0), C=Array(8).fill(0);
 for(let j=0;j<P;j++){O[j&7]+=t[a+j];C[j&7]+=1-t[a+j];}
 let h=0;
 for(let j=0;j<3;j++)h+=t[a+j]^t[a+j+P];
 const min=(a,b)=>{let k=0,s=0,p=Infinity;for(let i=0;i<8;i++){
 s+=Math.min(a[i],b[i]);k^=+(b[i]<a[i]);p=Math.min(p,Math.abs(a[i]-b[i]));}return s+(k?p:0);};
 // H=1 makes that two-edge path pay one independently of its target bit.
 const A=O.slice(),B=C.slice();
 for(let j=0;j<3;j++)if(t[a+j]!==t[a+j+P]){A[j]+=1-t[a+j];B[j]+=t[a+j];}
 return [min(O,C), min(A,B), h];
}
function tall(t,P){
 const N=t.length-P-2,E=new Int32Array(N),O=new Int32Array(N);
 const U=new Int32Array(t.length+P+9);
 for(let l=8;l<P;l*=2){
  U.fill(0);
  for(let j=t.length-1-l;j>=0;j--)U[j]=(t[j]^t[j+l])+U[j+2*l];
  let z=0;for(let j=0;j<P;j++)if(!(j&l))z+=t[j]^t[j+l];
  for(let a=0;a<N;a++){E[a]+=z;z+=U[a+l]-U[a+P+l]-U[a]+U[a+P];}
 }
 U.fill(0);
 for(let j=t.length-8;j>=0;j--){let z=0;for(let k=0;k<8;k++)z^=t[j+k];U[j]=z+U[j+8];}
 for(let a=0;a<N;a++)O[a]=U[a]-U[a+P];
 return {E,O};
}
function direct(t,P,a){
 let e=0,o=0;
 for(let l=8;l<P;l*=2)for(let j=0;j<P;j++)if(!(j&l))e+=t[a+j]^t[a+j+l];
 for(let j=0;j<P;j+=8){let z=0;for(let k=0;k<8;k++)z^=t[a+j+k];o+=z;}
 return [e,o];
}
function test(){
 let x=11, count=0;const rand=()=>{x=(Math.imul(1664525,x)+1013904223)>>>0;return (x>>>27)&1};
 for(const P of [16,32,64,128])for(let j=0;j<60;j++){
  const t=Array.from({length:2*P+7},rand),{E,O}=tall(t,P),d=Math.log2(P/8);
  for(let a=0;a<E.length;a++){
   const [e,o]=direct(t,P,a),[d0,c,h]=costs(t,P,a);
   let best=Infinity;
   for(let b=0;b<256;b++)if(!(pop(b)%2)){
    let s=0;for(let l=0;l<P;l++){
      const u=t[a+l]^((b>>(l&7))&1);
      if(l<3){const v=t[a+l+P]^((b>>(l&7))&1);s+=u|v;}else s+=u;
    }best=Math.min(best,s);
   }
   if(e!==E[a]||o!==O[a]||best!==c||d0>c||c>d0+h||4*c>7*e+4*o+4*h||e+o+h>(d+2)*c)throw Error([P,a,e,E[a],o,O[a],best,c]);
   count++;
  }
 }return count;
}
function census(B=1000000){
 const C=new Uint8Array(B+1),g=[],pr=[];let p=0;
 for(let i=2;i<=B;i++){if(C[i])continue;if(i*i<=B)for(let j=i*i;j<=B;j+=i)C[j]=1;if(i>2){if(p){g.push(((i-p)/2)&1);pr.push(i);}p=i;}}
 return [1024,8192,32768].map(P=>{
   const t=Uint8Array.from({length:g.length-P},(_,i)=>g[i]^g[i+P]),{E,O}=tall(t,P);
   let min=Infinity,at=0,hs=0;
   for(let a=0;a<E.length;a++){
    let h=0;for(let j=0;j<3;j++)h+=t[a+j]^t[a+j+P];
    const F=E[a]+O[a]+h;
    if(F<min){min=F;at=pr[a+2*P+2];hs=0;}if(F===min)hs++;
   }
   return [P,E.length,min,at,hs,P*Math.log2(P/8)/2+P/8+3];
 });
}
if(test()!==15600)throw Error("direct checks");
const r=census();
if(String(r.map(x=>x[2]))!=="1742,20581,99663")throw Error("prime table");
console.log(r);
```
