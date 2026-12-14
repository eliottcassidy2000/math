# Pascal profile distance certifies multiple paid drivers per lane

The [permanent coverage principle](https://github.com/eliottcassidy2000/math/blob/b7ec760f466672f47d315cd7326ee6789fbea183/research/heraclitus_gilbreath_permanent_binary_budget_by_projection_coverage_20261214.md) certifies one paid driver per low-address class whenever a block coefficient is nonzero. Keep the **whole word of block coefficients** in that class and compare it with the language of a *single* high-address driver. Many classes have to pay two or more. Factoring out periodic words also gives a simultaneous tail guarantee beyond a designated fixed cutoff.

## Proof

Let M be a power of two and fix one endpoint phase modulo M. Take q consecutive aligned M-blocks of the reversed prime-label tape. Write v_s(H) for their low-address Pascally inverted coefficient at s, 0≤s<M. If c_k is the global coefficient on the right edge, Lucas gives v_s(H)=XOR over h⊆H of c_(Mh+s). Order the observed blocks chronologically on the original prime index, so their reversed high addresses are H,H−1,...,H−q+1 (the unknown H changes with the later endpoint). A single lit c_(Mh+s) contributes the length-q transport profile w_h(H−j), where w_h(u)=1 iff u≥0 and h⊆u. Thus it contributes a word of the [complete Pascal profile dictionary](https://github.com/eliottcassidy2000/math/blob/bbd20818291f35bcfabd321ba7aa3a11602aeb5f/research/gilbreath_pascal_transport_profiles_first_occurrence_decoder_20261214.md), independently of H.

Let d(v) be the minimum number of nonzero dictionary words XORing to v. Then the observed word v_s costs at least d(v_s) paid drivers in that lane. Exception: c_0 is not a paid driver, so in lane zero quotient the distance by the subspace of constant words (equivalently take min(d(v),d(v+allones)). Different lanes cannot pay with the same c_k, so add the bounds in each phase, then minimize over phases.

For a stronger tail bound let R be any power of two. Every h<R has w_h periodic mod R on the nonnegative high indices observed here. Therefore all orders k<RM contribute an R-periodic q-word in each lane. Instead use the distance from the whole subspace of R-periodic words, with one generator per nonzero dictionary profile and unit edge lengths in the XOR Cayley graph. A multi-source breadth-first search from that subspace gives this distance exactly in the *relaxed profile dictionary*; actual profiles have to coexist at one H and could cost more. For R=1 this counts the tail past the low block itself; R=2,4,8 remove successively longer initial stretches of driver indices. These separate minima for nested cutoffs must not be added.

## Exact phase-uniform prime replay

For q=16 and M=4096 use the first 69,631 odd primes through 877,379. The plain nonzero-lane proof on these same blocks gives 4,093. Profile distances give a permanent whole-edge lower bound of **11,337** after c_0 is excluded. The tail counts are

```
orders at least      4,096    8,192    16,384    32,768
paid drivers        10,948   10,441     9,125     7,138
```

For M=2048 with 34,815 prime labels, the whole-edge guarantee is 5,654, and 3,552 survive after index 16,383. No later labels are used in either calculation. This counts drivers that contribute two full-gap units; it does not give the required moving local-tail dominance.

For reproducibility use the packed update c_new(0)=b_new, c_new(k+1)=c_new(k)+c_old(k) over F₂. Shifting the old row and applying a wordwise prefix XOR generates the entire new low block without recomputing a rectangular Pascal transform. Record each lane as a q-bit word. For N=(q+1)M−1 labels, the complete windows have exactly q representatives in every phase.

Archive routes: [Pascal first physical addresses](https://github.com/eliottcassidy2000/abstract-structures/commit/dc64b9797b43a3477bf7c528c5386beed4a6c34f) give the profile dictionary; [growing-wheel seam counts](https://github.com/eliottcassidy2000/abstract-structures/commit/5ab63b369bf5220607f6fd3dc7f1ae39557170cc) motivate pricing the full transcript rather than an OR of local successes; [exact mixed-prime alias ideals](https://github.com/eliottcassidy2000/abstract-structures/commit/09589175c3b2f2725580bd897353f677e6a844ae) motivate quotienting out low-order ambiguity before charging high-order witnesses.

```js
function primeBits(count){const s=1000000,c=new Uint8Array(s+1),p=[];for(let x=2;x<=s&&p.length<count;x++)if(!c[x]){if(x>2)p.push(x);if(x*x<=s)for(let y=x*x;y<=s;y+=x)c[y]=1;}if(p.length!==count)throw Error('sieve');return p;}
function wordD(q){
 const all=(1<<q)-1,D=new Set();
 for(let n=0;n<=4*q;n++)for(let i=0;i<=n;i++){
  let v=0;for(let t=0;t<q;t++)if(n-t>=i&&((n-t)&i)==i)v|=1<<t;if(v)D.add(v);
 }
 if(D.size!==q*q-q+1)throw Error('language');
 let d=new Uint8Array(1<<q).fill(255),S=[0];d[0]=0;
 for(let p=0;p<S.length;p++){let v=S[p];for(let u of D){let x=v^u;if(d[x]===255){d[x]=d[v]+1;S.push(x);}}}let holes=[];
 for(let R of [1,2,4,8].filter(x=>x<=q/2)){
  let a=new Uint8Array(1<<q).fill(255),A=[];
  for(let x=0;x<(1<<R);x++){let t=0;for(let j=0;j<q;j+=R)t|=x<<j;a[t]=0;A.push(t);}
  for(let k=0;k<A.length;k++)for(let u of D){let t=A[k]^u;if(a[t]===255){a[t]=a[A[k]]+1;A.push(t);}}
  holes.push([R,a]);
 }return {d,all,holes};
}
function lower(P,M,q){
 let {d,all,holes}=wordD(q),row=new Uint32Array(M/32), codes=new Uint16Array(M*M),N=(q+1)*M-1;
 for(let i=0;i<N;i++){
  let sh=P[i]>>1&1, pre=0;
  for(let j=0;j<row.length;j++){
    let o=row[j],u=(o<<1)|sh;sh=o>>>31;u^=u<<1;u^=u<<2;u^=u<<4;u^=u<<8;u^=u<<16;u^=-pre;pre=u>>>31;row[j]=u;
  }
  if(i<M-1)continue;let r=i&(M-1),t=Math.floor((i-(M-1))/M),flag=1<<t,k=r*M;
  for(let j=0;j<row.length;j++){let u=row[j];while(u){let b=u&(-u);codes[k+32*j+31-Math.clz32(b)]|=flag;u^=b;}}
 }
 let global=1e9,tail=1e9,base=1e9,F=holes.map(()=>1e9);
 for(let r=0;r<M;r++){let g=0,t=0,b=0,A=holes.map(()=>0);for(let j=0;j<M;j++){let v=codes[r*M+j];
  let h=Math.min(d[v],d[v^all]);g+=j?d[v]:h;t+=h;b+=+(j>0&&v!==0);for(let p=0;p<A.length;p++)A[p]+=holes[p][1][v];
 }global=Math.min(global,g);tail=Math.min(tail,t);base=Math.min(base,b);for(let p=0;p<A.length;p++)F[p]=Math.min(F[p],A[p]);}
 return {M,q,N,prime:P[N-1],global,tail,base,cutoffs:holes.map(([r],p)=>[r*M,F[p]])};
}
const P=primeBits(70000);
console.log([[512,8],[1024,16],[2048,16],[4096,16]].map(([m,q])=>lower(P,m,q)));
```
