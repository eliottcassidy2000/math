# Optimal four pure three-power strong clocks and the eight-site threshold

Inflate one marked vertex of a strong base into a transitive t-fiber, t≥1. Collapse each Hamilton path into its base word with r maximal runs of the mark, all unmarked vertices used once. Let F_r be the number of such directed words. Then H(t)=Σ F_r r!S(t,r), by choosing the physical mark-fiber occupants of each ordered run, whose internal order is forced. A *pure three-power* clock has H(t)=A·3^t+B for all positive integer t, A>0.

**Theorem.** Four pure marked strong cores of orders at most eight realize every odd residue modulo 2^M, M≥4. Four is the minimum number of pure families, and eight is the minimum possible maximum core order for an all-odd pure bank in this architecture.
```
order mask mark F1,F2,F3,F4   polynomial     mod16 classes
6     376  0    25,42,14,0    14·3^t−17      9,13
6     316  0    37,54,18,0    18·3^t−17      1,5
8     5901 0    83,90,30,0    30·3^t−7       3,7
8     95454 0   219,234,78,0  78·3^t−15      11,15
```
Masks are full lex smaller-to-larger arc bits, low bit first. These are actual strong Hamilton-count polynomials. The maximal witness order is 7+2^(M−3). This is modular realization, not absolute integer target coverage or a proof of Chan–Pak.

## Exact run condition
Each internal return needs at least two unmarked sites (a directed two-cycle is impossible), so 2(r−1)≤n−1. For n≤8 only r≤4 occurs. Expanding the surjection polynomial gives
H(t)=F₄4^t+(F₃−4F₄)3^t+(F₂−3F₃+6F₄)2^t+F₁−2F₂+3F₃−4F₄.
The exponential sequences are linearly independent by a Vandermonde test, so purity is exactly F₄=0,F₂=3F₃,F₃>0. For n7, F₄ is six times the number of unordered partitions of the six unmarked vertices into three mark-rooted directed triangles. It cannot cancel by combining different positive covers. The same purity test holds at arbitrary larger order, with F_r=0 for every r≥4 forced by the largest nonzero coefficient.
F₃ is even (exchange the two disjoint marked return blocks). Thus A is even and B odd by Rédei parity; each such clock covers at most two classes mod16. Hence at least four pure clocks are necessary.

## Exhaustive marked census
Fix mark 0 by relabeling, classify n−1 unmarked sites up to isomorphism by explicitly generating all permutations of a representative, and test every star signature on each representative. This exhaustive quotient may repeat a marked isomorphism class but cannot skip any. Test all old permutations and every nonadjacent gap-insertion mask covering every reversed old consecutive arc, then add its contribution to all compatible star signatures. Direct strong test on each resulting board. Results:
```
3: unmarked reps 1, tested 4, strong records 1, distinct pure 0, 3mod4 pure 0
4: unmarked reps 2, tested 16, strong records 8, distinct pure 0, 3mod4 pure 0
5: unmarked reps 4, tested 64, strong records 32, distinct pure 0, 3mod4 pure 0
6: unmarked reps 12, tested 384, strong records 254, distinct pure 2, 3mod4 pure 0
7: unmarked reps 56, tested 3584, strong records 2771, distinct pure 10, 3mod4 pure 2
8: unmarked reps 456, tested 58368, strong records 50668, distinct pure 63, 3mod4 pure 30
```
Only seven-site pure clocks in the 3mod4 half: 44·3^t−17 (mask9262, F1=115,F2=132,F3=44) and 48·3^t−21 (mask11290, F1=123,F2=144,F3=48). Their mod16 support is only {3,11}; every other pure clock through seven is 1mod4. Hence even unlimited pure families of base≤7 cannot cover all odd addresses, and the eight-site threshold is sharp.

Seven-site full list [B,A,witness] [[-5,18,1062],[-9,30,1801],[-25,34,11465],[-11,36,9838],[-29,38,1117],[-17,42,9619],[-17,44,9262],[-21,48,11290],[-5,50,26164],[-17,54,18044]].
Eight-site full list [B,A,witness] [[-7,30,5901],[-5,36,6925],[-37,42,4508],[-19,48,37779],[-15,50,6510],[-15,54,94284],[-5,54,39709],[-17,60,6766],[-1,60,103356],[-43,72,5442],[-49,76,5922],[-15,78,95454],[-41,84,95909],[-19,84,78524],[-79,86,95163],[-29,86,95484],[-27,90,195729],[-9,90,162940],[-53,96,103405],[-37,96,86509],[-5,100,203166],[-41,102,95436],[-25,102,169340],[-31,108,602990],[-11,108,186876],[-47,112,719341],[-43,112,177864],[-29,114,69827],[-35,116,137412],[-105,122,6507],[-17,126,203132],[-91,128,72171],[-7,130,203422],[-57,132,169655],[-17,132,186492],[-39,136,179397],[-29,136,1235609],[-79,140,102824],[-105,144,154471],[-55,144,604500],[-21,144,661731],[-69,146,169537],[-63,146,686581],[-5,150,203934],[-85,152,177832],[-101,158,162037],[-17,162,204028],[-33,168,661539],[-109,172,603483],[-101,188,170280],[-95,188,1235536],[-95,192,186448],[-93,192,212064],[-113,194,1209973],[-73,194,1217832],[-123,200,203258],[-97,204,686325],[-107,206,1235511],[-97,212,1193205],[-95,228,1235168],[-93,228,1457255],[-87,228,1226995],[-163,240,1202803]].

```javascript
function run(n){let m=n-1,E=[],ix=Array.from({length:m},()=>Array(m));for(let i=0;i<m;i++)for(let j=i+1;j<m;j++){ix[i][j]=ix[j][i]=E.length;E.push([i,j])}let total=1<<E.length,seen=new Uint8Array(total),reps=[],perm=[];function gen(p,remain){if(!remain.length){perm.push(p);return}for(let x of remain)gen([...p,x],remain.filter(y=>y!==x))}gen([],Array.from({length:m},(_,i)=>i));for(let b=0;b<total;b++)if(!seen[b]){let A=Array.from({length:m},()=>Array(m).fill(0));for(let [k,[i,j]] of E.entries())A[b>>k&1?i:j][b>>k&1?j:i]=1;for(let p of perm){let x=0;for(let [k,[i,j]] of E.entries())if(A[p[i]][p[j]])x|=1<<k;seen[x]=1}reps.push(b)}
let insert=[];for(let b=1;b<1<<(m+1);b++)if(!(b&(b<<1))){let r=b.toString(2).replace(/0/g,"").length;insert.push({b,r})}let hull=new Map,pure=new Map,near=new Map,counts={strong:0,all:0},families=new Map;for(let b of reps){let A=Array.from({length:m},()=>Array(m).fill(0));for(let [k,[i,j]] of E.entries())A[b>>k&1?i:j][b>>k&1?j:i]=1;let F=Array.from({length:1<<m},()=>[0,0,0,0,0]);for(let p of perm){let need=0;for(let i=1;i<m;i++)if(!A[p[i-1]][p[i]])need|=1<<i;for(let {b:I,r} of insert){if((I&need)!==need)continue;let pos=0,neg=0;for(let j=0;j<=m;j++)if(I>>j&1){if(j<m)pos|=1<<p[j];if(j>0)neg|=1<<p[j-1]}let free=((1<<m)-1)^(pos|neg);for(let x=free;;x=(x-1)&free){F[pos|x][r]++;if(!x)break}}}
for(let s=0;s<1<<m;s++){counts.all++;function reach(rev){let mark=1;for(let k=0;k<n;k++)for(let i=0;i<n;i++)if(mark>>i&1)for(let j=0;j<n;j++)if(i!==j){let a=!i?(s>>(j-1)&1):!j?1-(s>>(i-1)&1):A[i-1][j-1];if(a!==rev)mark|=1<<j}return mark===(1<<n)-1}if(!reach(0)||!reach(1))continue;counts.strong++;let [_,f1,f2,f3,f4=0]=F[s],coef=[f1-2*f2+3*f3-4*f4,f2-3*f3+6*f4,f3-4*f4,f4];let mask=0,k=0;for(let i=0;i<n;i++)for(let j=i+1;j<n;j++,k++)if(!i?s>>(j-1)&1:A[i-1][j-1])mask|=1<<k;let info={b,s,mask,F:F[s],coef};families.set(coef.join(),info);if(!f4&&!coef[1]&&f3){pure.set(coef.join(),info);if(f1%4===3)near.set(coef.join(),info)}}}let a=[...pure.values()].sort((a,b)=>a.coef[2]-b.coef[2]||a.coef[0]-b.coef[0]);let z=[...near.values()].sort((a,b)=>a.coef[2]-b.coef[2]);return {n,reps:reps.length,counts,pureCount:a.length,pure:a,otherHalf:z,familyCount:families.size}}
let results={};for(let n of [3,4,5,6,7,8]){let x=run(n);results[n]=x;console.log(n,x.reps,x.counts,x.pureCount,x.pure.map(a=>[a.mask,a.F,a.coef]))}
```
Direct independent subset Hamilton path DP on every distinct pure family at t=1,…,5 agrees exactly (375 comparisons).
```javascript
function direct(n,mask,t){let A=Array.from({length:n},()=>Array(n).fill(0)),k=0;for(let i=0;i<n;i++)for(let j=i+1;j<n;j++,k++)if(mask>>k&1)A[i][j]=1;else A[j][i]=1;let nodes=[...Array(t).fill(0),...Array.from({length:n-1},(_,i)=>i+1)],N=nodes.length,M=1<<N,o=Array(N).fill(0);for(let i=0;i<N;i++)for(let j=0;j<N;j++)if(i!==j&&(nodes[i]===nodes[j]?i<j:A[nodes[i]][nodes[j]]))o[i]|=1<<j;let dp=new Float64Array(M*N);for(let i=0;i<N;i++)dp[(1<<i)*N+i]=1;for(let m=1;m<M;m++){let b=m;while(b){let i=31-Math.clz32(b&-b);b&=b-1;let v=dp[m*N+i],c=o[i]&~m;while(v&&c){let j=31-Math.clz32(c&-c);c&=c-1;dp[(m|1<<j)*N+j]+=v}}}let H=0;for(let i=0;i<N;i++)H+=dp[(M-1)*N+i];if(!Number.isSafeInteger(H))throw Error("precision");return H}
let count=0;for(let n of [6,7,8])for(let {mask,coef} of results[n].pure)for(let t=1;t<=5;t++){let h=direct(n,mask,t),e=coef.reduce((s,v,i)=>s+v*(i+1)**t,0);if(h!==e)throw Error("mismatch "+[n,mask,t,h,e]);count++}console.log({count})
```

## Arithmetic selector and exact period
Each chosen A=2a with a odd. Modulo 2^(M−1), powers of 3 generate exactly the units congruent to 1 or 3 mod8 and have order 2^(M−3): induction by successive squaring gives v₂(3^(2^j)−1)=j+2 for j≥1. Given odd target h choose its clock via mod16. Then a^(-1)(h−B)/2 lies in this subgroup. Solve the exponent within one period by discrete logarithm or bit lifting, using the positive representative t=2^(M−3) for the zero exponent. The cores are strong, so replacing one vertex by any nonempty transitive block preserves strong connectivity. Exact modular replay at each M=4,…,18 covers every odd address in 262,136 clock/exponent checks. Unlike the six-site eventual clocks with nonzero 2^t term, there is no requirement t≥M for a pure clock.
```javascript
const clocks=[[14,-17],[18,-17],[30,-7],[78,-15]];
for(let M=4;M<=18;M++){let mod=2**M,period=2**(M-3),seen=new Uint8Array(mod);for(let [A,B] of clocks){let v=1;for(let t=1;t<=period;t++){v=(3*v)%mod;seen[(A*v+B+mod)%mod]=1}}for(let h=1;h<mod;h+=2)if(!seen[h])throw Error("missing residue")}
```

## Bridges
[Marked run inflation](https://github.com/eliottcassidy2000/math/commit/17f5d4aacd00cd5d1a76ae9d5655f41971fe9675), [second dyadic seam](https://github.com/eliottcassidy2000/math/commit/880912e8c270f406e2cd45b3f41da1a4799ffc40), [complementary triangle pairs](https://github.com/eliottcassidy2000/math/commit/1aaf0ab0a55a14fabcb46559d5a3176287a4e2d2), [Lucas/Mersenne clocks](https://github.com/eliottcassidy2000/math/commit/3e81b8657650234674de4893aa3acfe6108a29ac). Run counts, literal path weights and arithmetic periods are separate certificates. The output is a modular selector, not exact absolute coverage.
