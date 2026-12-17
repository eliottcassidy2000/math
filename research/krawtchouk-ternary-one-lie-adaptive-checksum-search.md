# Ternary projective shells: one lie costs only logarithmic adaptive overhead

For m=3^k−1 and unknown common λ∈F_3^×, [the fixed-bank theorem](https://github.com/eliottcassidy2000/math/blob/c05a24e40eec0ed6219d32abec2ac114c1d5dbb6/research/krawtchouk-ternary-projective-digit-fault-bank-exact.md) gives exactly 3(k+1) distinct reads to correct one wrong report, feasible for k≥3. Here a deterministic adaptive decoder recovers **both** the shell and λ in at most

    k+3+ceil(log₂(k+2))

distinct reads, with no erasures. This gives 9 rather than 12 on the 27-shell copy inside m=78. The bound is not claimed sharp adaptively.

For a ternary digit a of the shell, let d be −1,0,1 when a is 0,1,2, respectively, and c=1 when a=1 and 0 otherwise. A weight with digit 1 at indices I and digit 2 at disjoint indices J gives λ∏_(i∈I)d_i·(−1)^(Σ_(j∈J)c_j), by the digit table. In particular the two types of errors in one initial digit, changing its zero status or flipping its nonzero sign, can be screened separately.

**1. Read a systematic bank.** Read weight 0 and all weights 3^i, giving provisional (λ,x_0,...,x_(k−1)), where x_i=λd_i. If provisional λ=0, the lie is already spent: the center flags from the other reports are true, so the all-2 weight recovers λ after undoing their signs. Otherwise let the nominal world be the unique one given by this bank. Every viable nonnominal world has already spent its lie, differing in one displayed report. It either flips λ without changing the center set, toggles one center flag, or flips one nonzero d_i with no other change.

**2. Check the center flags and scale.** Read the all-2 weight. It differs from nominal for every toggled flag and every flip of λ, and not for any nonzero sign flip. If it disagrees, every surviving world has spent its lie: the nominal world used it on the new read, and nonnominal worlds spent it in the bank. If the check reports 0, only the nominal world is possible. Otherwise distinguish nominal, flipped scale, or one of k changed positions by a code with T=ceil(log₂(k+2)) bits. Give nominal the all-zero code, flipped scale the all-one code, and assign k distinct other codes to the k positions. For each bit read the zero/2 weight whose 2-positions are exactly the positions with bit 1. These reports relative to nominal give the desired code. The weight is nonempty, proper, and no two weights coincide: reserve every unit bit vector for some position (possible since k≥T for k≥3). If a position is isolated, one fresh type-i read with a 2 at another index gives its actual d_i after undoing the known other center flag. The budget in this branch is k+1+1+T+1.

**3. Check the nonzero signs.** If the all-2 check agrees with nominal, only nonzero sign flips remain as alternatives. Let I be the nominal nonzero positions. If I is empty return nominal. Otherwise check the product over I using its digit-1 weight. If I has size one, add a digit 2 at another position to avoid the systematic read. Since all candidates have the same center flags, this decoration changes no test outcome. Agreement certifies nominal. If it disagrees the lie is spent in every surviving world, and the candidates are nominal or one sign flip in I. Binary search using products over subsets now costs at most ceil(log₂(|I|+1)) reads: each query detects membership of the flipped position in its subset. No nonempty subset need be tested twice, since a repeated membership question cannot split its current candidates. With |I|≥2, use proper subsets after the whole-set check; singleton subsets can be decorated by a 2 as above. With |I|=1, use a second decoration for the last test (k≥3 provides distinct choices). The total is at most k+3+ceil(log₂(k+1)) here.

The argument is an adaptive product/center checksum, not repeated nominal readings. It uses [separate scalar fault accounts](https://github.com/eliottcassidy2000/absolute-shtuka/blob/28b245d917539cf442a8f3a526a1c89163fa2c03/sources/project04-adaptive-separate-scalar-report-budget.md) to certify when alternatives have spent the lie, [sunflower feedback](https://github.com/eliottcassidy2000/math/blob/8f826b180b1177a22df9ea843a7e65ba60d91e2e/research/weil-sunflower-two-batch-gap-any-disjoint-petal-count.md) to separate dedicated reads from tests pooling positions, and [the anchored gain hub](https://github.com/eliottcassidy2000/math/blob/f669b952088635502e58bbf8b5aaeeb985e90080/research/erdos600_hall_single_gain_hub_polynomial_decoder_20261214.md) to keep a flipped scale distinct from a local coordinate change. The triangular application is to the specified restricted copy, not an arbitrary 79-shell tournament observer or a prime tape.

## Replay

Exhaust every world, lie position along the strategy, and wrong ternary value for k=3,...,6. The strata also include no lie. The decoder checks physical distinctness.

```js
const replay=()=>{
function run(k){
 const powers=Array.from({length:k},(_,i)=>3**i),N=3**k,C=N-1,T=Math.ceil(Math.log2(k+2));
 const digit=(x,i)=>Math.floor(x/powers[i])%3;
 const W=w=>Array.from({length:k},(_,i)=>digit(w,i));
 const val=(j,l,w)=>W(w).reduce((v,b,i)=>v*[[1,2,1],[1,0,2],[1,1,1]][digit(j,i)][b]%3,l);
 const check=(answer)=>{
  const used=new Set(),ask=w=>{if(used.has(w))throw "reread";used.add(w);return answer(w);};
  let l=ask(0);const x=powers.map(ask),cent=x.map((v,i)=>v===0?i:-1).filter(i=>i>=0),act=x.map((v,i)=>v!==0?i:-1).filter(i=>i>=0);
  const decode=(x,l)=>x.reduce((s,z,i)=>s+powers[i]*(z===0?1:z===l?2:0),0);
  const cm=s=>s.reduce((v,i)=>cent.includes(i)?3-v:v,1);
  if(l===0){l=ask(C)*cm(powers.map((_,i)=>i))%3;return [decode(x,l),l,used.size];}
  const nom=decode(x,l), c=ask(C),C0=val(nom,l,C);
  if(c!==C0){
   if(c===0)return [nom,l,used.size];
   const codes=Array.from({length:T},(_,i)=>1<<i);
   for(let z=1;codes.length<k;z++)if(z!==(1<<T)-1&&!codes.includes(z))codes.push(z);
   let key=0;
   for(let t=0;t<T;t++){const w=codes.reduce((W,z,i)=>W+((z>>t&1)?2*powers[i]:0),0);
    if(ask(w)!==val(nom,l,w))key|=1<<t;}
   if(key===0)return [nom,l,used.size];
   if(key===(1<<T)-1){l=3-l;return [decode(x,l),l,used.size];}
   const i=codes.indexOf(key),w=powers[i]+2*powers[(i+1)%k],nv=ask(w);
   x[i]=nv*cm([(i+1)%k])%3;return [decode(x,l),l,used.size];
  }
  const probe=I=>{
    let w=I.reduce((s,i)=>s+powers[i],0);
    if(I.length===1){const i=I[0];w+=2*powers.find((z,j)=>j!==i&&!used.has(w+2*z));}
    return w;
  };
  if(!act.length)return [nom,l,used.size];
  const w=probe(act);
  if(ask(w)===val(nom,l,w))return [nom,l,used.size];
  let pool=[...act,-1];
  while(pool.length>1){
    const A=pool.filter(i=>i>=0).slice(0,Math.floor(pool.length/2)),q=probe(A);
    const hit=ask(q)!==val(nom,l,q);pool=pool.filter(i=>A.includes(i)===hit);
  }
  if(pool[0]>=0)x[pool[0]]=3-x[pool[0]];
  return [decode(x,l),l,used.size];
 };
 let worst=0,count=0;
 for(let j=0;j<N;j++)for(const l of [1,2])for(let at=-1;at<k+T+3;at++)for(const off of [1,2]){
   let n=-1;const [a,b,q]=check(w=>(val(j,l,w)+(++n===at?off:0))%3);
   if(a!==j||b!==l||q>k+T+3)throw [k,j,l,at,off,a,b,q];worst=Math.max(q,worst);count++;
 }
 return [k,worst,count];
}
return [3,4,5,6].map(run);
};
if(JSON.stringify(replay())!=='[[3,9,1080],[4,10,3564],[5,11,11664],[6,12,37908]]')throw "replay";
```
