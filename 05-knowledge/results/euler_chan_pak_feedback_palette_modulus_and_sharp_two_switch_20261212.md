# Feedback seams: a sharp six-path pair, and a modulus obstruction to gap two

Consider replacing an entire tournament block while keeping the large read of an enclosing seam constant. There is an exact root-of-unity obstruction in a simple physical feedback seam, and a sharp two-arc example at order eight.

For a tournament Q on n vertices, let P_Q(k) count assignments to k labeled colors, with a chosen Hamilton path in each nonempty color class and a unique empty path. Thus P_Q(1)=H(Q) and
```
    P_Q(2) = Σ_(S⊆V) H(Q[S]) H(Q[V−S]).
```
By the [Rédei–Berge odd-cycle expansion](https://arxiv.org/abs/2307.05569), multiply the usual weights 2 for each disjoint directed odd cycle and then choose one color per such cycle and one per uncovered vertex. This gives
```
    P_Q(z) = Σ_C 2^|C| z^(n−Σ_(L∈C)|L|+|C|),
```
where C ranges over vertex-disjoint collections of odd directed cycles of length at least three. In particular every exponent of z has parity n. The empty collection gives z^n; all other coefficients are even. Also P is multiplicative under ordered joins: for each coloring the path of a color across the join must concatenate the paths in the two modules.

## An integral penalty for fixing multiple color reads

For two equal-order cores, if P_T(q)=P_U(q) at any collection of distinct positive q≥2, then
```
       H(T)−H(U) is divisible by 2 Π_q (q²−1).
```
Write P_T(z)−P_U(z)=2 z^(n mod 2) R(z²), then divide by the monic integer factors X−q². Evaluate at X=1. Thus equality of the two-color read freezes Hamilton counts modulo **6**; equality of the three-color read freezes them modulo **16**. Both bounds are sharp for actual equal-order cores, below. Keeping all four reads at 2,3,5,7 simultaneously forces a **2¹¹·27** modulus on any hidden Hamilton change. The formal gates have not given independent small signed choices just because their rational dimensions separate.

At orders through six the two-color read already determines H among tournament classes. Order seven is the first collision, with H=153 and 159 at P(2)=1812. For the three-color read there are equal 8-core values P(3)=36,477 at H=237 and 253, attaining the sharp 16 gap. Both are verified by canonical vertex augmentation and exact subset convolution, not by treating an arbitrary polynomial as realizable.

## A physical 2ⁿ rail with two switches on four old vertices

Take a common-core block Q, add endpoints a,b with a beating every core vertex and every core vertex beating b, but set b→a. Then the full Hamilton count is
```
                    H(Q) + P_Q(2).
```
If the feedback arc is unused, a is first and b last. If used, deleting b→a leaves two separately ordered colors of Q, either of which may be empty. This is a legal tournament construction.

Here is a concrete pair of eight-core boards. Number the vertices 0,…,7. Encode upper comparison bits consecutively (i,j) in lexicographic order, most significant first. Start at word **2065** and flip at (0,3) and (2,6), two disjoint arcs covering four marks. The four outcomes are:
```
    edits              H(Q)     P_Q(2)
    neither             19       1024
    first only          65       1808
    second only          5        512
    both                25       1024
```
Thus two physical switches together cancel the enclosing seam's large color read, even though neither switch alone does. Append any transitive tail of r vertices to the core as an ordered join before installing the feedback endpoints: the tail contributes H=1 and P(2)=2^r. This gives **2^(r+10)+19 and 2^(r+10)+25** at every r≥0 with the identical two-switch instructions, while preserving every comparison outside those two marked old arcs. The difference of six is the smallest nonzero change possible at fixed P(2) and equal order, by the divisibility theorem. This is a reusable exact finite family, not interval coverage or a 2-gap construction.

Even letting different-sized cores use different amounts of transitive padding cannot produce a gap-two pair centred at a multiple of 3 with an exactly equal padded P(2). The parity of P_Q's exponents implies P_Q(2)≡(−1)^n H(Q) modulo 3. If the final common read is zero mod 3, both constants are zero, ruling out gap two. Otherwise the only distinct residues of H are ± the common read, so a gap of two has midpoint zero mod 3 in its Hamilton constants. The feedback counts' midpoint is then nonzero mod 3. Thus a third physical seam, or an actually changing color read, is needed for those centers.

## Replay

```js

const code=(n,E,p)=>{let s=0;for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)s=2*s+E[p[i]][p[j]];return s;};
function canon(n,E){
 const S=E.map(row=>row.reduce((s,x)=>s+x,0)),D=Array.from({length:n},(_,i)=>i).sort((a,b)=>S[a]-S[b]);
 let o=2**(n*(n-1)/2);
 function f(i){if(i===n){o=Math.min(o,code(n,E,D));return;}for(let j=i;j<n&&S[D[j]]===S[D[i]];j++){
  [D[i],D[j]]=[D[j],D[i]];f(i+1);[D[i],D[j]]=[D[j],D[i]];
 }}
 f(0);return o;
}
function decode(n,s){const E=Array.from({length:n},()=>Array(n).fill(0));for(let i=n-1;i>=0;i--)for(let j=n-1;j>i;j--){E[i][j]=s%2;s=Math.floor(s/2);E[j][i]=1-E[i][j];}return E;}
function step(n,old){
 let U=new Set();for(const k of old){
 const e=decode(n-1,k);
 for(let b=0;b<1<<(n-1);b++){const E=e.map((r,i)=>r.concat(b>>i&1));E.push(Array.from({length:n},(_,i)=>i===n-1?0:1-(b>>i&1)));U.add(canon(n,E));}
 }return [...U];
}
function stats(n,E,colors){
 const N=(1<<n)-1,dp=Array.from({length:N+1},()=>Array(n).fill(0)),H=Array(N+1).fill(0);H[0]=1;
 for(let i=0;i<n;i++)dp[1<<i][i]=1;
 for(let a=1;a<=N;a++)for(let i=0;i<n;i++)if(dp[a][i]){H[a]+=dp[a][i];for(let j=0;j<n;j++)if(E[i][j]&&!(a>>j&1))dp[a|1<<j][j]+=dp[a][i];}
 let C=H;
 for(let k=1;k<colors;k++){let B=[];for(let a=0;a<=N;a++){let v=H[0]*C[a];for(let w=a;w;w=(w-1)&a)v+=H[w]*C[a^w];B[a]=v;}C=B;}
 return [H[N],C[N]];
}

let U=[0],first=0;
for(let n=2;n<=7;n++){
 U=step(n,U);const X=new Map();
 for(const u of U){const [h,c]=stats(n,decode(n,u),2);if(X.has(c)&&X.get(c)!==h&&!first)first=n;X.set(c,h);}
}
if(first!==7||U.length!==456||stats(7,decode(7,205904),2).join()!=="153,1812"||
 stats(7,decode(7,205986),2).join()!=="159,1812")throw Error("first collision");
const E=decode(8,2065),D=[[0,3],[2,6]],Y=[];
for(let m=0;m<4;m++){const C=E.map(r=>r.slice());D.forEach(([i,j],k)=>{if(m>>k&1){C[i][j]^=1;C[j][i]^=1;}});Y.push(stats(8,C,2));}
if(JSON.stringify(Y)!=="[[19,1024],[65,1808],[5,512],[25,1024]]"||
 stats(8,decode(8,135337088),3).join()!=="237,36477"||
 stats(8,decode(8,2638016),3).join()!=="253,36477")throw Error("sharp examples");
```
