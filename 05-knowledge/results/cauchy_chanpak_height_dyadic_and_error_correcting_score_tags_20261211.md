# One arc, three independent reads: height, a full dyadic address, and a resilient score tag

In the ten-vertex-base physical +2 family there are three simultaneous, distinct reads at one fixed order:

1. Choose any normalized height in the previously established common interval and approximate it with the earlier prefix accuracy.
2. Prescribe the *actual lower Hamilton path count* modulo 2^d, for any odd residue.
3. Independently prescribe an unlabelled score tag, recoverable from either endpoint even if e individual entries of the outdegree multiset are replaced adversarially.

This extends [Hadamard's full guarded dyadic address](https://github.com/eliottcassidy2000/math/commit/ebbb75d8d8efea5df3e3f55b42e5238ed1cf5b07) and [Ramanujan's noiseless score decoder](https://github.com/eliottcassidy2000/math/blob/951670120dd530695cf47ae07acee4505d4582a2/05-knowledge/results/ramanujan_chanpak_reserved_tape_unlabelled_score_decoder_20261211.md). It uses the [Fano one-lie work](https://github.com/eliottcassidy2000/math/blob/033f379e210096415fba20cc006a361617f26761/05-knowledge/results/fermat_fano_nondiagonal_fixed_one_lie_exact_threshold_20261211.md) as design inspiration: use disjoint distinguishing coordinates, not a reconstruction from a noisy global score evaluation. The Fano theorem is not used in the proof.

## Placement and length

Choose a length-p prefix w for the height. Given a binary tag codeword z of length k, append BB and then XBB for each bit, with X=A for 1 and X=B for 0. Take this whole word as the arbitrary prefix in Hadamard's all-prefix joint guard theorem. Append the ten repair contacts, the two-letter guard, and A^r B^s with r+s=L fixed in advance. For d≥5 set Q=2^(d−5), T=max(8,d,p+3k+2), choose L≡0 mod 16 and L≥2T+2Q−1, and restrict r,s≥T. The admissible r interval contains Q slots of each parity. Thus every odd residue remains available for every tag. The order is 28+p+3k+2+L (10 seed vertices, six initial B contacts, p+3k+2 prefix contacts, twelve repair/guard contacts, L run contacts). The height approximation error stays O((3/4)^p), since changing any contacts beyond the original w can affect a first visit only if no old prefix contact reached that bin, and s≥p handles its last visit. The physical edit still changes exactly one arc and adds two paths.

## Reliable score read

Write m for the number of contacts after the ten-vertex base; include the six initial B's in this indexing. At position j, numbered from zero, switching B→A changes the corresponding vertex's degree from E_j+2 to E_j, with E_j=m+5−j. The only changes to old degrees relative to the all-B reference are the two pivot degrees: {5,6} is replaced by {5+a,6+a}, where a is the total number of A's. The two edit sides have the same multiset. This is Ramanujan's exact degree computation.

For each marker j retain just the histogram bins E_j and E_j+2. The pairs are disjoint. A different contact could alter these bins only at index j−2 or j+2; those positions are fixed B by the padding. Subtract the all-B reference. The ideal marker template is (1,−1) for A and (0,0) for B. The old pivot values 5,6 lie below the protected bins. Their shifted replacement contributes nonnegative noise of total mass at most two, irrespective of the length or contents of the unprotected suffix. A corrupted degree reading contributes at most two to the L¹ error, so e lies leave the full projected vector at distance at most 2e+2 from its ideal template.

A binary code with Hamming distance at least 2e+3 gives templates at distance at least 4e+6. Nearest-template decoding is therefore unambiguous for every suffix and on both physical endpoints. This also works if the height prefix varies: the protected bins use its length, not its letters. For fixed e and b tag bits one may take k=b+O_e(log(b+2)) by the elementary greedy binary code, deleting radius-(2e+2) Hamming balls around each chosen word. Consequently the order cost is O(p+b+2^d) with fixed e. The score read is genuinely independent of the actual Hamiltonian congruence, not a surrogate for it.

## Ordinary tournament metagraph consequences

For any one height band, k-bit code C, and odd residue precision d at the common order, the construction gives at least |C|·2^(d−1) distinct ordinary physical +2 edges. Tags distinguish even the noisy score read, and for a fixed tag the lower endpoint's actual count separates the edges with different residues. Restricting the lower residues to one class mod four gives the guarantee of |C|·2^(d−2) vertex-disjoint edges: lower and upper endpoints then have different fixed mod-four classes, and residues distinguish endpoints within each side. No claim is made about exact absolute height or about joint odd-prime addresses. Euclid's separate varying-order 2–3 ladder and Lagrange's 13-adic fold do not transfer merely by matching an address space.

## Exact replay of the new degree read

The following test builds both ordinary tournaments and checks the protected score bins with variable prefix, guard and tail. The corruption tests include all projected signed degree replacements, including replacements only one endpoint of which is visible. Hamilton automatic guard coverage is inherited from the separate cited proof, not inferred from these score checks.

~~~js

const seed=[[3,5,6,8],[0,4,5,6,8],[0,1,3,6],[1,4],[0,2,5,6,7,8],[2,3,6],[3],[0,1,2,3,5,6],[2,3,5,6,7]];
function scores(U,side){
 const w="BBBBBB"+U,N=10+w.length,a=Array.from({length:N},(_,i)=>new Set(seed[i]||[])),F=Array(N).fill(0);
 if(side){a[1].delete(0);a[0].add(1);}
 a[9]=new Set([2,3,5,6,7]); for(const i of [0,1,4,8])a[i].add(9);
 for(let j=0;j<w.length;j++){
  const v=10+j;
  for(const u of [0,1,3,4,8])if(u===3||(w[j]==="B"&&(u===0||u===1)))a[v].add(u);else a[u].add(v);
  for(const u of [9,7,5,2,6])a[v].add(u);for(let y=v+1;y<N;y++)a[v].add(y);
 }
 for(let i=0;i<N;i++)for(let j=i+1;j<N;j++)if(a[i].has(j)===a[j].has(i))throw Error("not tournament");
 for(const o of a)F[o.size]++;
 return F;
}
const tags=["BBBBBBBBBB","AAAAABBBBB","BBBBBAAAAA","AAAAAAAAAA"];
function run(){
 let checks=0, corrupted=0;
 const templates=tags.map(z=>[...z].flatMap(c=>c==="A"?[1,-1]:[0,0]));
 const dist=(x,y)=>x.reduce((s,v,i)=>s+Math.abs(v-y[i]),0);
 for(let p=0;p<=3;p++)for(let h=0;h<2**p;h++)for(const g of ["BA","BB"])for(const r of [2,8,16,29,41])for(const s of [2,9,19]){
  const head=Array.from({length:p},(_,i)=>(h>>i)&1?"A":"B").join("");
  for(let m=0;m<tags.length;m++){
   const z=tags[m],w=head+"BB"+[...z].map(c=>c+"BB").join("")+"AABAABBAAA"+g+"A".repeat(r)+"B".repeat(s);
   const F0=scores(w,0),F1=scores(w,1),ref=scores("B".repeat(w.length),0);
   if(String(F0)!==String(F1))throw Error("score-blind edit");
   const bins=[...z].flatMap((_,i)=>{const E=6+w.length+5-(6+p+2+3*i);return [E,E+2]});
   const read=bins.map(i=>F0[i]-ref[i]), as=[...w].filter(c=>c==="A").length;
   if(dist(read,templates[m])>2||read.some((v,i)=>v!==templates[m][i]+Number(bins[i]===as+5||bins[i]===as+6)))throw Error("projection");
   checks++;
   for(let u=-1;u<bins.length;u++)for(let v=-1;v<bins.length;v++){
    const y=read.slice(); if(u>=0)y[u]--;if(v>=0)y[v]++;
    const q=templates.map(T=>dist(T,y));
    if(q[m]>4||q.some((a,i)=>i!==m&&a<=q[m]))throw Error("decode");
    corrupted++;
   }
  }
 }
 return [checks,corrupted];
}

console.log(run()); // [1800,793800]
~~~
