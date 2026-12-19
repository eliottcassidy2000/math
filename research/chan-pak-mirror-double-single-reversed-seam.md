# Full path count of a mirror double with one reversed seam

Let U be a nonempty tournament with marked vertex a. Write h=H(U) for its directed Hamilton-path count, e for the count ending at a, and set
```
k = Σ_{a∈S⊆V(U)} H_start=a(U[S]) H(U[V(U)\S]),
```
where an empty path has count one. Take U on the plus shore and its converse on the minus shore. Direct all cross arcs plus to minus, except reverse the matched arc a+→a−. Reflection exchanges the two shores and reverses direction. For this tournament T the two counts are
```
H(T) = h² − e² + k²,     F(T) = h − e + k,
```
where F counts paths fixed by reflecting and reversing. In particular **the full count is 1 or 5 modulo 8**. This restricts this construction, not the Chan–Pak spectrum generally.

**Proof.** With no down-crossing minus→plus, the two Hamilton paths on the shores can be chosen independently, except that the plus path cannot end at a+ while the minus path starts at a−. These contribute h²−e² full paths and h−e reflection-fixed paths. With a down-crossing, it occurs exactly once, through a−→a+. The shore pattern is plus-before, minus-before, plus-after, minus-after, the two interior blocks nonempty and the exterior blocks possibly empty. The two plus blocks are an ordered decomposition into paths with the second starting at a. The reverse of the two minus blocks, transported by the mirror, is another such decomposition. All other needed cross-arcs point plus to minus automatically and cannot be the reversed marked arc. Thus the choices are independent and there are k², with precisely the diagonal k reflection-fixed. The start counts for k use subsets containing a and no arcs between the two plus blocks are tested.

For parity without invoking any path-counting theorem, the mirror involution gives H(T)≡F(T) mod 2 but that alone is not enough. Apply Rédei's oddness theorem to U and to the tournament U with a new vertex z which loses to every original vertex except a. The latter count is h−e+k: if z is last there are h−e choices; otherwise its successor is a and the same two-block decomposition gives k. Hence e and k have equal parity. Odd squares are 1 mod 8, even squares are 0 or 4 mod 8, giving the claimed exclusion. Precisely, H(T)≡5 mod 8 iff e,k are even and e≢k mod 4.

**Sharpness and limitations.** If U is transitive and a has d successors, d≥1, then h=1, e=0, k=2^d, giving 1+4^d full paths and 1+2^d fixed paths; the sink choice gives 1. Modulo 16 all four allowed classes occur, witnessed by counts 1, 5, 153, 45, respectively. A one-flip tournament has F=3, H=5 on a two-vertex transitive shore with a its source, whereas the unflipped double of a directed triangle has F=3, H=9. Thus even the exact fixed count alone does not identify the full count. The one-flip tournament is strongly connected iff a can reach all of U: the reversed seam is the only way from minus to plus, so all plus vertices must be reachable from a+ within their shore, and conversely the mirrored condition lets every minus vertex reach a−.

The all-plus starting case is the [sharp owner-lift minimum](https://github.com/eliottcassidy2000/math/blob/c6e4c3b1129112909d6bda1130abcc790dd42ca4/research/littlewood-chan-pak-exact-owner-lift-minimum-mirror-count.md); the [owner-tournament parity](https://github.com/eliottcassidy2000/math/blob/b3553b41fb00dcace92ba21724d90401c83b17cf/research/riemann-chan-pak-mirror-path-owner-tournament.md) survives this change because the cross blocks between distinct pairs were untouched. Our difference-of-squares identity uses both shores, unlike parity of individual half-orders. It does not exclude residue 3 or 7 for multiple reversed seams or more general self-converse constructions. The [Chan–Pak target](https://www.math.ucla.edu/~pak/papers/DominoPermanent16.pdf) concerns the full count, not F.

## Replay

Direct full-path subset DP and direct mirror-half enumeration agreed with the two formulas in 5,405 marked labeled cases (every order from one through five); the tests also found the four residues modulo 16 above. The proof is independent of these checks. Run in JavaScript:
```js
console.log((function(){let cases=0, examples={};for(let n=1;n<=5;n++){const N=1<<n,mask=N-1;for(let t=0;t<1<<(n*(n-1)/2);t++){const U=Array.from({length:n},()=>Array(n).fill(false));let j=0;for(let a=0;a<n;a++)for(let b=a+1;b<n;b++){U[a][b]=!!(t>>j++&1);U[b][a]=!U[a][b];}
function paths(m,arc){const f=(1<<m)-1, dp=Array.from({length:f+1},()=>new Array(m).fill(0));for(let i=0;i<m;i++)dp[1<<i][i]=1;for(let s=1;s<=f;s++)for(let i=0;i<m;i++)if(dp[s][i])for(let j=0;j<m;j++)if(!(s>>j&1)&&arc(i,j))dp[s|1<<j][j]+=dp[s][i];return dp;}
const p=paths(n,(i,j)=>U[i][j]), sum=x=>x.reduce((a,b)=>a+b,0), H=sum(p[mask]);
for(let a=0;a<n;a++){let x=p[mask][a], y=0;const r=paths(n,(i,j)=>U[j][i]);for(let s=0;s<N;s++)if(s>>a&1)y+=r[s][a]*(s===mask?1:sum(p[mask^s])); const f=(i,j)=>i<n&&j<n?U[i][j]:i>=n&&j>=n?U[j-n][i-n]:i%n===a&&j%n===a?i>=n:i<n;const count=sum(paths(2*n,f)[N*N-1]);let fix=0;function rec(s,i){if(s===mask){if(f(i,(i+n)%(2*n)))fix++;return}for(let v=0;v<2*n;v++)if(!(s>>(v%n)&1)&&(i===-1||f(i,v)))rec(s|1<<(v%n),v);}rec(0,-1);if(count!==H*H-x*x+y*y||fix!==H-x+y||![1,5].includes(count%8))throw Error([n,t,a,H,x,y,count,fix]);const rem=count%16;if(!examples[rem])examples[rem]=[n,t,a,H,x,y,count,fix];cases++;}
}} return {cases,examples};})());
```
