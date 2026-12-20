# Antipodal Paley tournaments: a mod-eight obstruction and the first spectra

[The mirror-fixed path collisions](https://github.com/eliottcassidy2000/math/blob/3f606a6a4d388244dcc83f00bb8fc818a10737f1/research/euler-paley-six-vertex-mirror-fixed-path-collisions.md) show that counting fixed paths does not recover all Hamiltonian paths. There is nevertheless a universal obstruction for this entire construction, one level finer than the usual parity theorem.

Let T have a fixed-point-free involutory anti-automorphism σ, and write C* for the directed odd cycle obtained by applying σ and reversing C. Count each unordered pair {C,C*} once. Let b be the number of these cycle pairs which **intersect**, not the number which can be packed disjointly. Then
```
# directed Hamiltonian paths(T) ≡ 1 + 4b   (mod 8).
```
In particular every such count is 1 mod 4. No enlargement of an even centered Paley board can realize the 3 mod 4 half of the Chan–Pak target without breaking the fixed-point-free mirror.

## Why the overlap is the surviving bit

Use [Grinberg–Stanley's Rédei–Berge cycle formula](https://arxiv.org/abs/2307.05569): sum 2^r over collections of r pairwise vertex-disjoint nontrivial directed odd cycles; the remaining vertices are singletons and the empty collection contributes 1. Modulo 8 only one- and two-cycle collections matter. Every odd cycle has different reflected vertex support, since an odd-sized support cannot be invariant under a fixed-point-free pairing. Thus one-cycle contributions come in reflected pairs, each with total weight 4. Two-cycle collections not fixed by folding come in pairs of total weight 8 and disappear. The fixed two-cycle collections are precisely {C,C*} with disjoint supports, each contributing 4. The disjoint pairs are therefore counted twice and cancel, leaving exactly the intersecting pairs. Intersection is equivalent to C containing at least one entire named antipodal pair.

With one fixed vertex (as in an odd centered Paley support), the same argument mod 4 instead gives 1+2f, where f is the number of individually reflected odd cycles. Every such cycle must contain that fixed vertex. This identifies which piece of marked structure has to be retained to escape the even residue obstruction.

## Complete small spectra, not just Paley examples at one prime

For 2m vertices, write each antipodal pair as (i,i′), oriented i→i′. For every unordered pair of indices i<j there are two independent arc bits, i versus j and i versus j′, with their mates forced by the anti-automorphism. Thus exactly 2^(m(m−1)) encodings cover the labeled charts after the within-pair normalization; identify only permutations of the m pairs. These quotient counts classify the marked involution, not unmarked tournament isomorphism classes.

For m=3 there are 12 marked classes and the exact possible Hamiltonian totals are
```
1, 5, 9, 17, 29, 33, 37, 41, 45.
```
For m=4 there are 176 marked classes and 104 distinct totals, with minimum 1 and maximum 661. Two marked classes hit each upper endpoint, and their mirror-fixed path counts are 9 at six vertices and 35 at eight vertices. This is a finite census, not an eventual density assertion.

Every fixed finite chart above occurs as an induced even centered Paley tournament at **every sufficiently large prime p≡3 mod 4**. Choose distinct nonzero representatives a₁,…,a_i inductively. Appending x requires prescribed quadratic-character signs on x, x−a_j and x+a_j (the sign on x enforces the arc between x and −x, incorporating the fixed square class of 2). These 2i+1 linear factors have distinct roots. Expanding the indicators and applying the [multiplicative Weil estimate](https://web.math.princeton.edu/~nalon/PDFS/aghp4.pdf#page=9) to the nontrivial products gives p/2^(2i+1)+O_i(sqrt(p)) compatible non-root choices. This is positive once p is large depending only on m. Conversely every centered even Paley support has the prescribed anti-automorphism. Thus the finite spectra describe the *whole* large-prime Paley subclass at those sizes, while the mod-eight formula holds at every size and does not invoke a field.

## Integer replay

```js
function census(m){
const n=2*m, slots=[];for(let i=0;i<m;i++)for(let j=i+1;j<m;j++)slots.push([i,j],[i,j+m]);
const ind=(i,j)=>j<m?2*((i*(2*m-i-1)>>1)+(j-i-1)):1+2*((i*(2*m-i-1)>>1)+(j-m-i-1));
function board(k){let A=Array(n).fill(0);for(let i=0;i<m;i++)A[i]|=1<<(i+m);for(let t=0;t<slots.length;t++){let [i,j]=slots[t],ii=(i+m)%n,jj=(j+m)%n;if(k>>t&1){A[i]|=1<<j;A[jj]|=1<<ii;}else{A[j]|=1<<i;A[ii]|=1<<jj;}}return A;}
function codeOf(A,p){let k=0;for(let t=0;t<slots.length;t++){let [i,j]=slots[t],jj=j<m?p[j]:p[j-m]+m;k|=((A[p[i]]>>jj)&1)<<t;}return k;}
let ps=[];function build(p){if(p.length===m)ps.push(p);else for(let i=0;i<m;i++)if(!p.includes(i))build([...p,i]);}build([]);
function paths(A){let S=1<<n,dp=Array.from({length:S},()=>new Int32Array(n));for(let i=0;i<n;i++)dp[1<<i][i]=1;
for(let k=1;k<S;k++)for(let i=0;i<n;i++)if(dp[k][i])for(let y=A[i]&~k;y;y&=y-1){let j=31-Math.clz32(y&-y);dp[k|1<<j][j]+=dp[k][i];}
return dp[S-1].reduce((a,b)=>a+b,0);}
function fixed(A){let c=0;function go(k,u){if(k===(1<<m)-1){c+=(u<m);return;}for(let j=0;j<n;j++)if(!(k>>(j%m)&1)&&(u<0||A[u]>>j&1))go(k|1<<(j%m),j);}go(0,-1);return c;}
let visited=new Uint8Array(1<<slots.length),stats=[],reps=new Map();for(let k=0;k<visited.length;k++){if(visited[k])continue;let A=board(k);for(let p of ps)visited[codeOf(A,p)]=1;let r=[k,paths(A),fixed(A)];stats.push(r);let q=r[1]+":"+r[2];if(!reps.has(q))reps.set(q,[]);reps.get(q).push(k);}
return [stats,[...reps].sort((a,b)=>Number(a[0].split(":")[0])-Number(b[0].split(":")[0]))];
}
for (const [m,n,k,M] of [[3,12,9,45],[4,176,104,661]]) {
  const [rows]=census(m);
  const totals=[...new Set(rows.map(r=>r[1]))].sort((a,b)=>a-b);
  if(rows.length!==n||totals.length!==k||totals[0]!==1||
     totals.at(-1)!==M||totals.some(x=>x%4!==1)) throw Error("spectrum");
  console.log({m,totals,winners:rows.filter(r=>r[1]===M)});
}
```

Archive transfers: [anonymous histogram and path collisions](https://github.com/eliottcassidy2000/math/blob/204a799e0c2ada739602187962ea898127d5f3b4/research/hadamard-paley-anonymous-histogram-hamilton-path-collisions.md) distinguish local motif data from paths; [the size-only cubic moment](https://github.com/eliottcassidy2000/math/blob/e1caa1bf03892712c9d63d01cd43794c12156d7e/research/shannon-gilbreath-paley-ramp-third-moment-reads-directed-triangles.md) counts triangles but discards the named intersections; the [observation atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md) recommends exactly the extra overlap bit that survives the mod-eight quotient. This obstructs one construction class, not the conjecture.
