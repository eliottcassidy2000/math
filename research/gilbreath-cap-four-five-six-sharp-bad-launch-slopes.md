# Sharp bad-launch growth at caps four, five and six

Extend [Euclid's cap-three result](https://github.com/eliottcassidy2000/abstract-structures/blob/8e544dd7aa086de298de8e4e60465cc8d529421d/abstract-concepts/gilbreath-cap-three-sharp-bad-launch-count.md). A word of nonnegative drivers is hole-free if each driver is at most one plus its suffix sum. For a hole-free word A, a bad positive launch is an x from 1 to 1+sum(A) whose trajectory under the absolute folds has a hole, in that same suffix sense. All these launches pass the current apex test.

**The exact maximum positive bad count is 4n−16 at cap 4 for n≥9, 5n−17 at cap 5 for n≥10, and 6n−21 at cap 6 for n≥9.** Unlike cap three's slope 3/2, each of these slopes equals the whole driver cap. More generally for every fixed K≥4 the fraction of all permitted launches that can be made bad tends to 1, and the maximum bad count is Kn−O_K(1). These are adversarial integer lists, not statements about prime gaps.

### Suffix certificate

Retain the passing bound u=1+sum(A) clipped at 2K+1, and for x=0,…,2K retain the trajectory sum clipped at 2K+1 and the bad bit. Prepending d≤min(K,u) takes x to y=|x−d|; badness is inherited from y unless x>1+sum(trajectory from y). For x>2K the new first slack exceeds the next slack (difference x−2d>0), so badness is exactly that from y=x−d. Thus the count gain is new low bad count at x≤2K minus old low bad count at y≤2K−d, in each case restricted by the passing bound. This uses the same suffix factor as the [general bounded-cap atlas](https://github.com/eliottcassidy2000/math/blob/68885ada5caec7696b3d2fa96718cb59787829b3/research/weil-gilbreath-bounded-cap-all-append-suffix-register.md), but optimizes over words instead of reading one word.

Keep score H−Kn for H counting bad launches including zero. At width 9 initialize the greatest score for each state and close under prepend, retaining old scores. At a fixed point this proves an all-width bound. Subtract the bad-at-zero bit for the positive count.
```
cap | closure states | passes including final test | max inclusive score | max positive score
4   | 2461           | 9                           | -15                 | -16
5   | 15429          | 13                          | -16                 | -17
6   | 85815          | 17                          | -20                 | -21
```
The explicit optimal words at lengths 9,10,9 respectively are 444214311, 5555425311, 666426321. Each has all launches 0,…,2K bad and reach at least 2K+1. In such a state prepending K leaves every low launch bad and increases the inclusive and positive counts by exactly K. This proves attainment at all later widths.

### All larger fixed caps

From a saturated word at cap K, prepend K+1. For every x≤2(K+1), the old input |x−(K+1)| lies in 0,…,K+1, which is within the old saturated range because K+1≤2K. The new word is saturated at cap K+1 and its reach still exceeds twice its new cap. Start from the cap-four word and repeat. For any fixed target cap prepend that cap repeatedly to obtain the asserted slope. The trivial upper bound is Kn+1, since passing launches at positive heights number 1+sum(A). This construction only uses bounded-cap words in the integer comparison model of the [staircase atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-staircase-address-survival.md).

### Complete replay of the closure

```js
function prove(K){
  const H=2*K,X=H+1,id=a=>[a.u,a.b,...a.s].join(",");
  const initial={u:1,b:0,s:Array.from({length:X},(_,i)=>i)};
  const cnt=(b,n)=>{let z=0;for(let i=0;i<=n;i++)z+=(b>>i)&1;return z;};
  function go(a,d){
    if(d>a.u)return null;
    let u=Math.min(X,a.u+d),b=0,s=[];
    for(let x=0;x<=H;x++){
      let y=Math.abs(x-d);
      s.push(Math.min(X,x+a.s[y]));
      if((a.b>>y&1)||x>1+a.s[y])b|=1<<x;
    }
    return [{u,b,s},cnt(b,Math.min(H,u))-cnt(a.b,Math.min(H-d,a.u))];
  }
  const put=(V,a,score)=>{
    let k=id(a);if((V.get(k)?.[1]??-Infinity)>=score)return false;
    V.set(k,[a,score]);return true;
  };
  let V=new Map;put(V,initial,0);
  function step(copy){
    let W=copy?new Map(V):new Map,changed=false;
    for(const [a,v] of V.values())for(let d=0;d<=K;d++){
      let q=go(a,d);if(q)changed=put(W,q[0],v+q[1]-K)||changed;
    }
    V=W;return changed;
  }
  for(let i=0;i<9;i++)step(false);
  let rounds=1;while(step(true))rounds++;
  let inc=-Infinity,pos=-Infinity;
  for(const [a,f] of V.values()){
    inc=Math.max(inc,f);pos=Math.max(pos,f-(a.b&1));
  }
  const w={4:"444214311",5:"5555425311",6:"666426321"}[K];
  let a=initial,total=0;
  for(const d of [...w].reverse().map(Number)){
    const q=go(a,d);a=q[0];total+=q[1];
  }
  if(a.b!==(1<<X)-1||a.u!==X||total-1!==K*w.length+pos)throw Error(w);
  return [V.size,rounds,inc,pos].join(",");
}
if(prove(4)!=="2461,9,-15,-16"||prove(5)!=="15429,13,-16,-17"||
   prove(6)!=="85815,17,-20,-21")throw Error("certificate");
```
