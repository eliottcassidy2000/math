# Exact one-error total read budgets on the first two elliptic boards

A sixty-word sector needs twelve worst-case adaptive reads with one possible false answer, by [the sector replay](https://github.com/eliottcassidy2000/math/blob/1efa25b3c307a77d623b27e75641421986e2a4f5/research/cauchy-elliptic-interval-one-wrong-read-budget.md). The different quantity needed for a product lower bound is its optimal **truthful-path depth with one-error certification**. It is exactly **eleven**.

Consequently for the four labeled equal-price boards, in order G,C31,C5,trivial, the total adaptive read budgets with one possible error are

    26 exactly, 74 exactly, [97,98], [299,300].

At the last level the upper bound needs at most three physical repeats, only on the two singleton arcs. This sharpens the [earlier product bounds](https://github.com/eliottcassidy2000/math/blob/dbc00950d270f5b73b8ae1086a03f9ab03ec07b9/research/hardy-elliptic-one-lie-sharp-physical-rereads.md). No claim is made about which endpoint is correct for the last two boards.

## Clean-depth recursion

Keep candidate sets A and B with zero or one mismatches. On a truthful path only an answer with new A nonempty is possible. But stopping still requires the union A∪B to be a singleton, since a board from B explains the same transcript with one lie. Use the clean branches of the standard state recursion, with the necessary count |A|≤2^d at remaining depth d. Unlike the full adversarial replay, do **not** use (d+1)|A|+|B|≤2^d: lied paths need not be bounded by d for this objective. Truthless branches may fall back to any valid decoder, since all surviving candidates there have spent the lie. The replay below excludes depth ten and verifies eleven, with rotation making the first query arbitrary. The signed isometry transfers the result to the second sixty-word sector.

```js
const W = [];
for (let s=0;s<20;s++) for (const l of [9,10,11]) {
  let x=0; for(let j=0;j<l;j++) x|=1<<((s+j)%20); W.push(x);
}
const full=(1n<<60n)-1n;
const S=Array.from({length:20},(_,i)=>W.reduce((m,w,k)=>
  m|((w>>i)&1?1n<<BigInt(k):0n),0n));
function pc(x){let n=0;while(x){x&=x-1n;n++;}return n;}
const memo=new Map();
function wins(a,b,d,root=false){
  const n=pc(a),j=pc(b);
  if(!n||n+j<=1)return true;
  if(!d||n>2**d)return false;
  const key=a|(b<<60n)|(BigInt(d)<<120n);
  if(memo.has(key))return memo.get(key);
  const qs=[];
  for(let i=0;i<(root?1:20);i++){
    const a1=a&S[i],a0=a^a1,b1=(b&S[i])|a0,b0=(b&~S[i])|a1;
    const z0=d*pc(a0)+pc(b0),z1=d*pc(a1)+pc(b1);
    if(Math.max(pc(a0),pc(a1))<=2**(d-1))
      qs.push([Math.max(z0,z1),z0>=z1,a0,b0,a1,b1]);
  }
  qs.sort((x,y)=>x[0]-y[0]);
  for(const [,sw,a0,b0,a1,b1] of qs){
    if(sw ? wins(a0,b0,d-1)&&wins(a1,b1,d-1)
          : wins(a1,b1,d-1)&&wins(a0,b0,d-1)){
      memo.set(key,true);return true;
    }
  }
  memo.set(key,false);return false;
}
if(wins(full,0n,10,true)||!wins(full,0n,11,true))throw Error("clean depth");
```

## Product lower and upper bounds

For m independent free bits and r independent sixty-word sectors, a truthful adversary can force two reads of each free bit and eleven in each structured sector. To make this formal, play each factor's own clean-depth adversary independently; observations in other factors cannot eliminate a local candidate with at most one mismatch. Therefore some truthful transcript in any valid full decoder has length at least 2m+11r.

One more query is forced in the worst case. At the last query of such a truthful transcript, some other candidate was still compatible before that query, else the decoder can be shortened at that node. It is eliminated by the truthful answer. Flip just that last response: the true candidate acquires one mismatch and the eliminated candidate matches the flipped answer, so both are now compatible. At least one additional query is necessary. This gives 2m+11r+1.

For the upper bound, first read each free bit twice, tiebreaking any disagreement by a third copy. Once a disagreement is found the lie is spent, and all unfinished factors use their noiseless strategies. Otherwise decode each structured factor using its twelve-read strategy, robust to one lie even if the other factor needed none. The two cases cost at most 2m+1+7r and 2m+12r, respectively, so the latter bounds the maximum for r≥1. Three physical representatives suffice for any ordinary factor coordinate: if a strategy asks a fourth time, its value is already fixed by a majority, and one can simulate that response without a new query. Only the two physical singletons may need repeated sites, and among them at most three repeats occur. Substituting the four product counts (m,r)=(7,1),(31,1),(37,2),(138,2) gives the stated values.
