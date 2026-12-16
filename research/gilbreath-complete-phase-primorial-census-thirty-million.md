# Two-ended primorial census through boundary prime 30 million

The [20-million audit](https://github.com/eliottcassidy2000/math/blob/5dcefa8cc60fd4ee704442293a7310d793dab403/research/gilbreath-complete-phase-primorial-product-tree-census.md) finds six exceptional tariffs. A further exact block-product scan through all candidate boundary primes (ple30,000,000) finds **no new eligible hit**. The eligible length range is (L+2le30,000,000). In the large range this checks 464,467 phase-0 boundary primes and 464,268 phase-4 boundary primes, for 928,735 tests. The odd-prime sieve has 1,857,858 entries. The only hits in that range remain (p=661) and (p=316769), both at residue −26. The four direct small-length cases are inherited from the cited audit. This is a finite cutoff, not a claim of exhaustiveness at arbitrary lengths.

At a product-tree node, the left child needs the same earlier prefix reduced to its product. For the right child, multiply by precisely the entire left product before reducing to the right product. At a leaf, update the residue once per prime. This computes the actual odd-prime prefix modulo each destination and never replaces it by the product over all odd integers.

```js
function census(N){
 const c=new Uint8Array((N>>1)+1),P=[];
 for(let p=3;p<=N;p+=2)if(!c[p>>1]){P.push(p);if(p*p<=N)for(let k=p*p;k<=N;k+=2*p)c[k>>1]=1;}
 const blocks=[];
 for(let i=0;i<P.length;i+=64){let product=1n;for(let j=i;j<Math.min(P.length,i+64);j++)product*=BigInt(P[j]);blocks.push(product);}
 const tree=[blocks];while(tree.at(-1).length>1){let l=tree.at(-1),m=[];for(let j=0;j<l.length;j+=2)m.push(l[j]*(l[j+1]??1n));tree.push(m);}
 const hits=[],counts=[0,0];let sample=[];
 function go(level,index,value){
  if(level>0){const a=tree[level-1][2*index],b=tree[level-1][2*index+1]; go(level-1,2*index,value%a);if(b)go(level-1,2*index+1,(value%b)*(a%b)%b);return;}
  const i=64*index;for(let j=i;j<Math.min(P.length,i+64);j++){
   const p=P[j], x=Number(value%BigInt(p));if(p<=463&&[17,137].includes(p))sample.push([p,x]);
   if(p>463&&(p%8===1||p%8===5)){
    const ok=z=>((z%p)+p)%p===0;const phase=p%8===1?4:0;counts[phase/4]++;
    let h=phase===4?[x+11,x+26,3*x+52,x+13]:[4*x+35,x+26,x+20];
    if(h.some(ok))hits.push([p,p-2,phase,x,phase===4&&ok(x+13)?3:2,h.findIndex(ok)]);
   }
   value=(value*BigInt(p))%blocks[index];
  }
 }
 go(tree.length-1,0,1n);return {N,primes:P.length,counts,hits,sample};
}

const a=census(30000000);
if(a.primes!==1857858||a.counts.join()!=='464467,464268'||
 JSON.stringify(a.hits)!=='[[661,659,0,635,2,1],[316769,316767,4,316743,2,1]]')
 throw Error('census mismatch');
```
