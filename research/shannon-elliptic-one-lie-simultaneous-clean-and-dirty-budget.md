# One shared lie costs exactly one extra read over protected clean depths

**Exact finite named-read model.** Use the labeled level-11 equal-price orientation product, and allow named-coordinate rereads. A single adversarial wrong answer is shared by the whole board. The four adaptive worst-case totals are **26, 74, 97, 299**, in order G, C31, C5, trivial. The last two close the one-query intervals in [Neményi's clean-depth product proof](https://github.com/eliottcassidy2000/math/blob/0b2505235ae1c62747930970b1f2d6cabd6d320b/research/nemenyi-elliptic-one-lie-clean-depth-product-budgets.md). The executable certificate below supplies the missing simultaneous optimum: the *same* tree uses at most 11 reads on truthful paths and at most 12 with one lie. Separate existence of a clean-depth-11 tree and a worst-depth-12 tree does not give this conclusion.

## Product proof

By Neményi's lower bound a sector needs at least 11 reads on a truthful path compatible with correction of one lie. A free bit requires two. An adversary maintaining a truthful path in each independent factor forces the sums of their clean depths even under interleaving. Changing the final necessary answer to a disagreeing one yields two surviving inputs with at most one lie, so one additional answer is required. For clarity: just before this last query, the clean input and an alternative still fit. The opposite answer is compatible with the original input by spending the lie on the last query; it must also be compatible with some alternative (otherwise the original answer could not have resolved the previous ambiguity). Thus the product lower bound is clean sum plus one.

Run each factor's simultaneous tree sequentially. For an independent bit, two matching reads suffice; a disagreement calls for a third, so its clean/dirty caps are (2,3). For the interval and signed-isometric corner use (11,12), certified below. At most one factor can exceed its clean cap since exceeding it certifies the unique wrong answer was in that factor. Crucially one need not know in advance which factor will spend the lie. There are respectively 7,31,37,138 free bits and 1,1,2,2 sixty-word sectors. This gives 2k+11s+1 at all four levels. This model counts named queries including rereads, not an independent guarantee under distinct physical arcs. The strategy reads any named bit at most three times if it uses the following harmless rule: once all viable words agree on that bit, the query is eliminated, and after three answers on a bit all viable words necessarily agree. Thus where every relevant bit is represented by at least three physical copies, no rereads of a physical arc are required.

## Simultaneous certificate

A and B are disjoint masks of candidates with zero and one mismatch. A branch with A empty no longer has a clean deadline, but still has the ordinary remaining budget. The state transition and ordinary volume test are from [Cauchy's single-sector proof](https://github.com/eliottcassidy2000/math/blob/1efa25b3c307a77d623b27e75641421986e2a4f5/research/cauchy-elliptic-interval-one-wrong-read-budget.md). The recursion tries every coordinate whose two children pass that volume test. Ordering moves or children only speeds search. The first coordinate may be fixed by rotation. The exact certificate gives false for (11,11) and true for (11,12).

~~~js
const W=Array.from({length:60},(_,i)=>{
  let w=0;
  for(let t=0;t<9+i%3;t++)w|=1<<((Math.floor(i/3)+t)%20);
  return w;
});
const f=(1n<<60n)-1n;
const S=Array.from({length:20},(_,i)=>W.reduce((m,w,j)=>m|(((w>>i)&1)?1n<<BigInt(j):0n),0n));
const p=x=>{x-=x>>>1&0x55555555;x=(x&0x33333333)+(x>>>2&0x33333333);return (((x+(x>>>4))&0xf0f0f0f)*0x1010101)>>>24;};
const pc=x=>p(Number(x&0x3fffffffn))+p(Number(x>>30n));
const M=new Map();
function win(a,b,c,d,root=false){
  if(pc(a|b)<=1)return true;
  if(!d||(a&&!c)||(d+1)*pc(a)+pc(b)>2**d)return false;
  const k=a|(b<<60n)|(BigInt(c)<<120n)|(BigInt(d)<<126n);
  if(M.has(k))return M.get(k);
  const qs=[];
  for(let i=0;i<(root?1:20);i++){
    const a1=a&S[i],a0=a^a1,b1=(b&S[i])|a0,b0=(b&~S[i])|a1;
    const n0=d*pc(a0)+pc(b0),n1=d*pc(a1)+pc(b1);
    if(Math.max(n0,n1)<=2**(d-1))qs.push([Math.max(n0,n1),n0>=n1,a0,b0,a1,b1]);
  }
  qs.sort((x,y)=>x[0]-y[0]);
  const c1=Math.max(0,c-1);
  for(const [,sw,a0,b0,a1,b1] of qs){
    const yes=sw?win(a0,b0,c1,d-1)&&win(a1,b1,c1,d-1):win(a1,b1,c1,d-1)&&win(a0,b0,c1,d-1);
    if(yes){M.set(k,true);return true;}
  }
  M.set(k,false);return false;
}
if([win(f,0n,11,11,true),win(f,0n,11,12,true)].join()!=="false,true")throw Error("budget");
~~~
