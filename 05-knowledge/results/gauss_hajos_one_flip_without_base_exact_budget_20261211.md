# Optimal one-flip Hamilton-mate banks when the base is forbidden

December 11, 2026. This changes one condition in [Euler's balanced-forest bank](https://app.slack.com/archives/C0CR5PHT4LR/p1796985760535349): the bank cannot contain the base matching, and each reconnection orientation costs one slot. The two orientations of one pair can cost less than adding a new pair. The effect already occurs on twelve ports.

Fix a base perfect matching on \(2r\) ports, \(r\ge2\). A mate is a perfect matching whose union with a bank member is one alternating cycle (the union retains both copies of a common edge). Let \(d=2^{r-1}(r-1)!\) be the base's mate count. Each bank member is obtained by taking two distinct base edges and replacing them with one of their two nonidentity pairings. A bank contains \(m\) distinct such variants, with \(0\le m\le r(r-1)\). Regard the selected pairs as edges on the \(r\) base labels, each with a binary orientation mark; both variants may occur on the same pair.

For \(1\le c\le r\), take the balanced partition \((b_1,\ldots,b_c)\) of \(r\) into \(c\) positive parts (sizes differ by at most one), and put
\[
W_c=\frac{1}{4(r-1)!}
\sum_{s=1}^{r-1}[z^s]\prod_i(1+z^{b_i})\,(s-1)!(r-s-1)! .
\]
This is the normalized mass of two-component proposals whose partition no allowed pair crosses, for these component sizes. In particular \(W_1=0\), and \(W_r\) is the normalized mass of all two-component proposals. The exact maximum union, in units of \(d\), is:
\[
\begin{array}{ll}
0 & m=0,\\
1 & m=1,\\
1+W_r-\min\{W_{r-m}+2^{-m},\ W_{r-m+1}\}
    & 2\le m\le r-1,\\
1+W_r & r\le m\le r(r-1).
\end{array}
\]
The two terms are achieved by a balanced \(m\)-edge forest, or a balanced \((m-1)\)-edge forest with one edge read in both orientations. Thus a single polynomial-coefficient comparison, requiring no search on matchings, decides the winner at every size.

## Proof

If a proposal has at least three components in union with the base, a single flip cannot make it a mate. If it has two components, either reconnection works exactly when the pair crosses the component partition. A given unordered partition with part sizes \(s,r-s\) supports \(2^{r-2}(s-1)!(r-s-1)!\) proposals, by cyclic order and orientation on each part. Dividing by \(d\) and counting both sides of each partition gives the factor in \(W_c\).

If the proposal is a base mate, orient its alternating cycle and record at each base edge which endpoint is entered. For a flipped pair the variant preserving the alternating cycle is the one connecting the two entry ends and the two exit ends. Thus preferred variants are an affine cut-space vector over \(\mathbf F_2\). These local bits are independent and fair before quotienting by the simultaneous flip: for \(r\ge3\), fix a cyclic order of the base labels up to reversal and use one representative orientation. Each of the \(2^r\) endpoint bits yields one distinct mate for that order. For \(r=2\) the two reconnections are the two base mates and the single preferred bit is fair directly. This extends the [marked histogram for a star](https://github.com/eliottcassidy2000/math/commit/be6b5fffe8c3028d742d66f525b74213e64801eb). A mate avoids every chosen variant either with probability \(2^{-k}\), if the resulting incidence equations are consistent, or never, if inconsistent. Here \(k=r-c\) is the rank of the selected-pair graph, independently of whether an edge is repeated. Opposite variants on one pair impose contradictory equations. In general the obstruction is exactly an odd sum of the avoidance labels around some cycle, where a double edge can be a cycle of length two.

At a given rank, the two-component loss is minimized by balanced sizes. To see it, substitute the beta integral into the displayed coefficient sum. The size-dependent term in the integrand is \(\prod_i(t^{b_i}+(1-t)^{b_i})\), the nontrivial-partition subtraction being \(t^r+(1-t)^r\). For \(0<t<1\), \(t\ne1/2\), the logarithm of one factor is strictly convex in \(b_i\) (log-sum-exp of two slopes). Thus balancing strictly improves any unbalanced choice. The optimal lower loss strictly decreases with rank: merging two components removes at least one partition of positive weight. Therefore among consistent banks with \(m\le r-1\), rank \(m\) is strictly optimal, and it is attained by a balanced forest. Inconsistent banks require rank at most \(m-1\), whose optimum is achieved by duplicating either orientation in a balanced forest and then changing that duplicate to the opposite variant, equivalently buying both variants of that edge. At \(m\ge r\), a spanning tree plus the opposite orientation of one edge misses neither sector; extra variants cannot decrease coverage. This also characterizes the optimizers: each eligible branch of the minimum needs its indicated rank, balanced sizes, and consistency status, and at \(m\ge r\) one needs a connected pair graph with inconsistent avoidance equations. For \(m=1\) the one matching has exactly \(d\) mates.

## Where paying for both orientations matters

At \(r=6,m=4\), the balanced rank-four forest has loss \(1/60+1/16=19/240\). Three disjoint pairs with both orientations on one have loss \(3/40=18/240\), so this bank gains **16 actual mates**, since \(d=3840\). At \(m=r-1\), the doubled solution strictly wins for every \(r\ge4\): its loss is
\[
\frac{1}{2(r-1)\binom{r-2}{\lfloor(r-2)/2\rfloor}}<2^{-(r-1)}
\]
because the maximal binomial entry strictly exceeds the mean for \(r-2\ge2\). The two constructions tie at \(r=3,m=2\). Below \(m=r-1\), the replay finds exactly three strict doubled wins through \(r=100\): \((r,m)=(6,4),(9,7),(12,10)\). This last list is finite evidence, not a claim beyond the checked range. The formula itself holds at every size.

For general background on the matrix whose entries record Hamilton mates, see [Cygan, Kratsch and Nederlof](https://arxiv.org/abs/1211.1506). This is an optimization with the bank restricted to one-flip variants, not a claim about arbitrary banks or all multi-switch repairs.

## Exact replay

This independently enumerates all 4,164 variant banks for \(2\le r\le4\), tests literal alternating connectivity against all proposal matchings, and compares the optimal union at every budget. The final loop separately evaluates the formula for 4,851 interior budgets through \(r=100\).

~~~js
function match(V){
 if(!V.length)return [[]];
 return V.slice(1).flatMap((u,i)=>match(V.slice(1).filter((_,j)=>i!==j)).map(p=>[[V[0],u],...p]));
}
function mates(A,B,r){
 const p=new Int32Array(2*r);for(let i=0;i<2*r;i++)p[i]=i;
 const f=x=>p[x]===x?x:p[x]=f(p[x]);
 for(const [u,v] of A.concat(B))p[f(u)]=f(v);
 return p.every((_,i)=>f(i)===f(0));
}
const F=[1n];for(let i=1;i<=100;i++)F[i]=F[i-1]*BigInt(i);
function wNumerator(r,c){
 const q=Math.floor(r/c),h=r%c,A=Array(r+1).fill(0n);A[0]=1n;
 for(let i=0;i<c;i++){const b=q+Number(i<h);for(let s=r;s>=b;s--)A[s]+=A[s-b];}
 return A.reduce((v,x,s)=>s&&s<r?v+x*F[s-1]*F[r-s-1]:v,0n);
}
function bestNumerator(r,m){ // denominator 4(r-1)! in units of d
 const z=4n*F[r-1],total=z+wNumerator(r,r);
 if(!m)return 0n;
 if(m>=r)return total;
 const forest=wNumerator(r,r-m)+z/(2n**BigInt(m));
 if(m===1)return total-forest;
 const doubled=wNumerator(r,r-m+1);
 return total-(forest<doubled?forest:doubled);
}
const ck=b=>{if(!b)throw Error("check failed");};
let banks=0;
for(let r=2;r<=4;r++){
 const V=Array.from({length:2*r},(_,i)=>i),P=match(V);
 const A=Array.from({length:r},(_,i)=>[2*i,2*i+1]);
 const L=[];
 for(let i=0;i<r;i++)for(let j=i+1;j<r;j++){
  const C=A.filter((_,k)=>i!==k&&j!==k),[u,v]=A[i],[x,y]=A[j];
  L.push(C.concat([[u,x],[v,y]]),C.concat([[u,y],[v,x]]));
 }
 const masks=L.map(B=>P.reduce((x,C,i)=>mates(B,C,r)?x|(1n<<BigInt(i)):x,0n));
 const U=[0n],sizes=[0],high=Array(L.length+1).fill(0);
 for(let S=0;S<1<<L.length;S++){
  if(S){const b=S&-S;U[S]=U[S^b]|masks[Math.log2(b)];sizes[S]=sizes[S^b]+1;}
  let n=0;for(let x=U[S];x;x&=x-1n)n++;
  high[sizes[S]]=Math.max(high[sizes[S]],n);banks++;
 }
 const d=2n**BigInt(r-1)*F[r-1];
 for(let m=0;m<=L.length;m++)ck(BigInt(high[m])*4n*F[r-1]===d*bestNumerator(r,m));
}
let profiles=0,exceptions=[],top=0;
for(let r=2;r<=100;r++)for(let m=2;m<r;m++){
 const dif=(wNumerator(r,r-m+1)-wNumerator(r,r-m))*2n**BigInt(m)-4n*F[r-1];
 if(dif<0){if(m===r-1)top++;else exceptions.push([r,m]);}profiles++;
}
console.log({banks,profiles,exceptions,top});
~~~
