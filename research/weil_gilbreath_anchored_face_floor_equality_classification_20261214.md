# Equality in the anchored Gilbreath carry floor is a block-copy subcube

Use [Riemann's anchored face floor](https://github.com/eliottcassidy2000/math/blob/70ebffab818f1466a102e0e11719217b2c151b17/research/gilbreath_carry_tensor_permanent_anchored_face_floor_20261214.md). For a binary word x on the vertices of a k-cube, let F(x) list its parity on every face, including singleton faces, and W(x)=weight(F(x)). Doubling from x to (x,y) replaces its tensor by (F(x),F(y),F(x+y)), so the excess over 2W(x) is twice the number of faces that are odd on y and even on x.

## An equality test on the actual words

For every nonzero x, support(F(y)) is contained in support(F(x)) **if and only if y=0 or y=x**. Singleton faces first imply that support(y) is contained in support(x). If it is a nonempty proper subset, choose a vertex a of support(y) and a vertex b of support(x) but not support(y) of minimum mutual Hamming distance. The smallest binary face containing a,b contains no other vertex of support(x): any distinct vertex in that face is nearer to both endpoints, so its membership in either part contradicts the choice of a,b. Thus that face is even on x but odd on y. This gives a short certificate for any failed containment test.

It follows that at a single doubling, the anchored weight stays at its floor **only if the new half is zero or a literal repeat of the old half**. A repeat here is of the transition word, not automatically the half-gap parity word: integrating the transitions gives a parity repeat or a parity complement according to the XOR of one block.

## Every multi-scale optimizer

Fix a nonzero low-dimension block x of size 2^m at high address zero, and allow q more binary address bits. The exact floor is 2^q W(x). Equality holds exactly when:

1. Every block at a high binary address is either zero or precisely x.
2. The set of high addresses carrying x is a binary subcube containing zero.

To prove necessity, look at a low face on which F(x) is zero. Its high face-parity tensor must be entirely zero at equality, because every low face on which F(x) is one already pays at least 2^q (the nonzero minimum weight on the added q coordinates). In particular at each singleton high address the corresponding block has no low support outside F(x). The containment test shows it is zero or x. Thus the entire tensor is F(x)⊗F(z), where z is the indicator of high addresses carrying x. Its weight is W(x)W(z); z(0)=1. The minimum possible W(z)=2^q occurs exactly for the indicator of a binary subcube. For proof, split on a coordinate. If both halves are nonzero and different, all three tensors in the split are nonzero, each of weight at least 2^(q−1), so it is not minimal. If only one half is nonzero, or both are identical, equality requires that common nonzero half to be minimal. These are respectively a fixed or a free coordinate, and induction completes the classification and sufficiency.

This gives a nonminimal gap certificate too. If any block is neither zero nor x, the low face from the containment proof adds at least 2^q in a previously unused high fiber. If all blocks are copies or zeros but the selected addresses are not a subcube, then W(z)≥3·2^(q−1): split as above and induct, with the first nonminimal split paying three rather than two nonzero slices. Hence the excess in this second case is at least 2^(q−1)W(x). These bounds concern the number of parity-active comparison sites, not their signs or integer tolls.

## Replay and scope

The script exhausts 65,534 word-pair containments and 856 nonzero anchored extensions through dimension three. On the generated actual consecutive-prime transitions it sees no equality in the first sixteen doublings, ending at 65,536 transitions. A full plateau would require an exact copy/zero architecture. This does not exclude a finite growing dyadic period in the actual prime prefix of the kind needed by the [height-five timing reduction](https://github.com/eliottcassidy2000/math/blob/364ae643d15d4490170b97b8abc98e5c23aff633/research/gilbreath_prime_gcd_fences_and_late_tolls_20261214.md).

Archive mechanisms: the [curried prefix chart](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/pascal-quadratic-pulse-rank.md) distinguishes low-coordinate fibers from their high continuations; the [two-ribbon order correction](https://github.com/eliottcassidy2000/math/blob/2d340599d0b52224b99f2f2fe0b5d9958f954574/research/weil_rule90_order_cocycle_and_chanpak_dyadic_density_20261214.md) separates sites from signed corrections; the [missing-rung model](https://github.com/eliottcassidy2000/math/blob/33d8e584992ac0da8d47e1eec9f2f25530b9884a/research/weil_gilbreath_height_five_delayed_toll_and_white_run_20261214.md) realizes a long periodic-looking white slice without providing an actual prime-3 obstruction.

```js
const pc=x=>{let n=0;for(;x;x&=x-1)n++;return n;};
function faces(k){
 const a=[];for(let t=0;t<3**k;t++){
  let u=t,base=0,free=0;for(let j=0;j<k;j++){const h=u%3;u=Math.floor(u/3);if(h===1)base|=1<<j;if(h===2)free|=1<<j;}
  let mask=0;for(let b=free;;b=(b-1)&free){mask|=1<<(b|base);if(!b)break;}a.push(mask);
 }return a;
}
function audit(){
 let pairs=0,extensions=0,equalities=0;
 for(let k=0;k<=3;k++){
  const f=faces(k),N=1<<(1<<k);
  const s=Array.from({length:N},(_,x)=>f.map(z=>pc(x&z)&1)),w=s.map(a=>a.reduce((x,y)=>x+y,0));
  for(let x=1;x<N;x++)for(let y=0;y<N;y++){
   if(s[y].every((v,i)=>!v||s[x][i])!==(y===0||y===x))throw Error("support");
   pairs++;
  }
  for(let m=0;m<=k;m++){
   const L=1<<m,M=1<<(k-m),mask=(1<<L)-1,low=faces(m);
   for(let input=1;input<N;input++){
    const x=input&mask;if(!x)continue;
    let z=0,good=true;
    for(let j=0;j<M;j++){const y=(input>>(L*j))&mask;if(y!==0&&y!==x){good=false;break;}if(y)z|=1<<j;}
    const u=pc(z)-1,or=Array.from({length:M},(_,j)=>j).filter(j=>z>>j&1).reduce((a,j)=>a|j,0);
    const box=good&&pc(z)===(1<<pc(or));
    const gap=w[input]-M*low.filter(f=>pc(f&x)&1).length;
    if((gap===0)!==box)throw Error([m,k,input,z,or,u,gap]);
    ++extensions;if(box)++equalities;
   }
  }
 }
 return {pairs,extensions,equalities};
}
function primeHalves(){
 const N=1500000,p=new Uint8Array(N+1);
 for(let q=3;q*q<=N;q+=2)if(!p[q])for(let j=q*q;j<=N;j+=2*q)p[j]=1;
 let prev=0,last=-1,B=[];
 for(let q=3;q<=N;q+=2)if(!p[q]){
  if(prev){let g=((q-prev)/2)&1;if(last!==-1)B.push(last^g);last=g;}
  prev=q;
 }
 const stable=[];
 for(let k=0;2**(k+1)<=B.length;k++){
  const m=2**k;let zeros=true,same=true;
  for(let i=0;i<m;i++){if(B[m+i])zeros=false;if(B[i]!==B[m+i])same=false;}
  if(zeros||same)stable.push([k,zeros,same]);
 }
 return stable;
}
if(JSON.stringify(audit())!==JSON.stringify({pairs:65534,extensions:856,equalities:336})||primeHalves().length) throw Error("replay");
```
