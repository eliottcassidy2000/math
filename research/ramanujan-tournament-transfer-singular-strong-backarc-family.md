# Strong singular transfer matrices by a single back arc with two guards per side

The [six-site founder](https://github.com/eliottcassidy2000/each-problem/commit/d84cf7b2c9a44d923e9fe12b8ef9dfbd953cde9e) has a two-dimensional named kernel and all its ordinary ordinal paddings remain singular, but those paddings are not strong. A single extreme back arc produces an **infinite strongly connected family at every order n≥10**, with no claim that these larger tournaments are module-prime.

Let F be the founder (mask 8850), and form TT_l → F → TT_r with l,r≥2. Reverse only the arc between the first prefix vertex p and the final suffix vertex q, making q→p. All vertices now lie in one SCC: any vertex other than q reaches q, and from q one gets to p, which reaches every other vertex. (For p and q themselves the same circuit supplies the paths.) The original six-site F is still a module, so this answers the strong-family question but not the second module-prime founder question.

## Signed-cut cancellation

Use exactly the archived M_ab: sum over subset cuts with sign (−1)^|L|, left Hamilton path ending at a and right Hamilton path beginning at b, including the position-parity definition when a=b. Fix a,b in F.

If neither path uses q→p, every prefix vertex must be on the left, every suffix vertex on the right. Their orders are forced; each old cut term is multiplied by (−1)^l. If the left path uses q→p, choose a fixed suffix vertex q'≠q. Toggle q' between the ordered suffix segment immediately before q in the left path and the terminal ordered suffix segment in the right path. Insertion/removal preserves both legal Hamilton paths: before q there are only ascending steps, q' is strictly below q and above every core vertex, and the right path starts at a core vertex and cannot use the back arc. The toggle reverses the cardinality parity of the left subset and is an involution. The same reasoning when the right path uses q→p toggles a fixed prefix vertex p'≠p between its ordered segment just after p and the left path's initial prefix. The operation also works on the diagonal, where the two paths meet at a common core vertex.

All back-arc terms cancel. The exact core principal block is therefore (−1)^l M(F), with its unchanged two-dimensional kernel supported on the last founder triple and coordinate sum zero. The order-three automorphism of F cycles that triple and fixes all outside vertices. Every outside row is constant on the triple by equivariance of the signed-cut count, so those same two kernel vectors annihilate the entire matrix. This proves the family, not just a determinant experiment.

At n=10 take l=r=2; the rank is 8 and the block literally equals M(F). At n=11 take l=2,r=3; rank is 9. Thus strong singularity is not confined to the 6-node SCC. The n=7,8 nonsingularity of strong classes in the earlier study is consistent; no conclusion is claimed at n=9.

## Attempt at a second module-prime founder
I also tested all 3,096 strong module-prime boards in the labeled three-triangle circulant-attachment family on nine vertices (all eight triangle orientations and all 8³ circulant cross masks); all have full rank. There are another 664 strong boards with modules in the same family, and none is singular. A second test of two circulant five-vertex shores, with all four choices of orientation for each shore and 30 nonconstant circulant cross masks, gives 440 strong module-prime boards, all nonsingular. These are restricted symmetry families, not general censuses. A 16,000-draw search using a fixed LCG seed also found no strong module-prime nine-vertex founder (12,380 distinct retained labeled boards, modular screening followed by exact ranks). Hence the stronger question remains open.

## Replay of the back-arc construction and rank
```js
function mat(a){const n=a.length,N=1<<n;const E=Array.from({length:n},()=>new Float64Array(N)),B=Array.from({length:n},()=>new Float64Array(N));for(let i=0;i<n;i++)E[i][1<<i]=B[i][1<<i]=1;for(let s=1;s<N;s++){if(!(s&(s-1)))continue;for(let u=s;u;u&=u-1){const i=31-Math.clz32(u&-u),r=s^(1<<i);for(let v=r;v;v&=v-1){const j=31-Math.clz32(v&-v);if(a[j][i])E[i][s]+=E[j][r];else B[i][s]+=B[j][r];}}}
return Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>{const s=(N-1)&~((1<<i)|(1<<j));let z=0;for(let u=s;;u=(u-1)&s){const r=s^u;let p=0;for(let k=u;k;k&=k-1)p^=1;z+=(p?-1:1)*E[i][u|1<<i]*B[j][r|1<<j];if(!u)break}return z}));}
function rank(A){A=A.map(r=>r.map(x=>BigInt(x)));const n=A.length;let r=0,d=1n;for(let i=0;i<n;i++){let j=r;while(j<n&&!A[j][i])j++;if(j===n)continue;[A[r],A[j]]=[A[j],A[r]];for(j=r+1;j<n;j++){for(let k=i+1;k<n;k++){let x=A[j][k]*A[r][i]-A[j][i]*A[r][k];if(x%d)throw Error("division");A[j][k]=x/d}A[j][i]=0n;}d=A[r][i];r++;}return r}
function board(ms,rev){let a=Array.from({length:9},()=>Array(9).fill(0));for(let k=0;k<3;k++)for(let i=0;i<3;i++){let u=3*k+i,v=3*k+(i+1)%3,s=rev>>k&1;a[u][v]=1-s;a[v][u]=s;}let t=0;for(let i=0;i<3;i++)for(let j=i+1;j<3;j++){let m=ms[t++];for(let x=0;x<3;x++)for(let y=0;y<3;y++){let b=m>>((y-x+3)%3)&1;a[3*i+x][3*j+y]=b;a[3*j+y][3*i+x]=1-b}}return a}
function reach(a){for(let d=0;d<2;d++){let S=new Set([0]);for(const x of S)for(let y=0;y<a.length;y++)if((d?a[y][x]:a[x][y]))S.add(y);if(S.size!==a.length)return false}return true}
function module(a){let N=1<<a.length;for(let s=1;s<N-1;s++){if(!(s&(s-1)))continue;let ok=true;for(let x=0;x<a.length;x++)if(!(s>>x&1)){let v=-1;for(let y=0;y<a.length;y++)if(s>>y&1){if(v===-1)v=a[x][y];else if(v!==a[x][y]){ok=false;break}}if(!ok)break}if(ok)return s}return 0}
for(const [n,l,rankWant] of [[10,2,8],[11,2,9]]){
 const a=Array.from({length:n},()=>Array(n).fill(0));
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){
   let b=1;
   if(i>=l&&j<l+6){let x=i-l,y=j-l;b=8850>>(x*5-x*(x-1)/2+y-x-1)&1;}
   if(i===0&&j===n-1)b=0;
   a[i][j]=b;a[j][i]=1-b;
 }
 const M=mat(a);
 if(!reach(a)||rank(M)!==rankWant)throw Error('rank');
 for(let i=0;i<n;i++)if(M[i][l+3]!==M[i][l+4]||M[i][l+3]!==M[i][l+5])throw Error('kernel');
}
```

Archive links: the old [connected bicolored bipartite census](https://github.com/eliottcassidy2000/math/commit/d5bfb4c10ef1f2da33b341f7b3294104e25ebb80) keeps a literal shore split; [flip-rank criticality](https://github.com/eliottcassidy2000/math/commit/2fb49f36b6b176316215a00c54f43a447d417e76) separates a named kernel from the arc edit; [Walsh paired completions](https://github.com/eliottcassidy2000/math/blob/e653963e1536b2b6266fac2d3759814a75255ed3/research/walsh-paired-completions-and-thirty-nine-frames.md) retain the actual completion involution. Here the two spare guards are physical parity switches of the path cut; no arbitrary back arc or arbitrary modular decomposition preserves the kernel.
