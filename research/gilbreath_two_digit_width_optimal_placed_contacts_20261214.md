# Exact wall-read budget for optimally placed Gilbreath contacts at two-bit widths

Use the [marked K₄ contact inverse](https://github.com/eliottcassidy2000/abstract-structures/commit/baa0c7d749ab28d4b5ea8ede8b407511f7632799) in the cap-two, odd-reset, parity-zero-block model. Unlike an adjacent window, choose the positions of s distinct requested contacts freely, all inverse positions inside a long unpadded zero block. At width r=2^a+2^b, a<b, put g=2^a and q=2^(b−a). The exact minimum number of **individual wall reads**, over choices of the s positions and even allowing adaptive flag reads, is
```
s + 1 + min(q, ceil(2√s)).
```
For example at width 9 (q=8), request four contacts at offsets 0,1,8,9: they take **9** wall reads, versus **12** for four consecutive contacts. If the width has just one nonzero binary digit, the analogous minimum is s+1 by spacing the requested contacts by that digit. These are results of the cap-two model, not a proof about consecutive prime gaps.

## A cylinder with either a missing column or every column occupied

The support of one inverse is {0,g,gq,g(q+1)} up to translation/reflection. For a set T of request offsets the exact read budget is its sumset size with that support: independent admissible wall bits make every position of the union essential, including against adaptive reads, by flipping an unread bit on the all-zero transcript. The support preserves residues mod g. Normalize one occupied residue by dividing all offsets by g and write S={0,1,q,q+1}.

If T meets all q residues modulo q, the operation T→T+{0,q} adds at least one site to each residue fibre. Adding {0,1} then adds at least one more site globally. The result has at least |T|+q+1 sites.

If a residue is empty, translate T so residue q−1 is empty. Write its sites as (x,y) with integer y and x=0,…,q−2, representing x+qy. Adding S is now exactly adding the four corners of the unit lattice square, with no wrap across the seam. If the chart initially uses w distinct x coordinates and h distinct y coordinates, vertical expansion adds at least w sites and exposes at least h+1 y coordinates. Horizontal expansion adds at least one site on each of those. Thus the read count is at least |T|+w+h+1. Since wh≥|T| this is at least |T|+ceil(2√|T|)+1.

If requests use several residues modulo g, their read sets are disjoint. The surcharge min(q,ceil(2√s))+1 is strictly subadditive on positive sizes: if a term saturates the cap this is immediate, and otherwise use √(s+t)≤√s+√t and the ceiling inequality. Therefore splitting over residues cannot improve the bound, and cannot be optimal.

## Witnesses and rigidity

For ceil(2√s)<q, choose w=floor(ceil(2√s)/2) and fill consecutive rows of w sites, putting the remaining sites in one left-justified partial row. Its height h=ceil(s/w) gives w+h=ceil(2√s). The empty cylinder column keeps the unit-square expansion an ordinary lattice expansion, which uses exactly s+w+h+1 sites. For ceil(2√s)≥q, take s consecutive normalized offsets. In this range s≥q−1 (q is 2 or a power of two at least 4), so the sumset is the full interval of length s+q+1.

In the strictly dense regime q<ceil(2√s), every minimizer is a consecutive normalized interval, up to translation. It must meet all q residues. Equality forces T+{0,q} to be an ordinary interval, because adding a unit shift adds exactly one site only for an interval. Each original residue fibre must be a contiguous chain under step q, from which the expansion appended precisely the top site. Recovering T deletes the highest q sites of the expanded interval. In the strictly sparse regime, optimality requires equality in the lattice proof: each original vertical fibre is an interval, the y projection is an interval, every horizontal fibre after vertical expansion is an interval, and w+h=ceil(2√s). These conditions are also sufficient in the missing-column chart.

## Replay

```js

function cost(T,q){
 const R=new Set();for(const x of T)for(const s of [0,1,q,q+1])R.add(x+s);return R.size;
}
function exact(q,s){return s+1+Math.min(q,Math.ceil(2*Math.sqrt(s)));}
function build(q,s){
 const k=Math.ceil(2*Math.sqrt(s));
 if(k>=q)return [...Array(s).keys()];
 const w=Math.floor(k/2);
 return Array.from({length:s},(_,i)=>i%w+q*Math.floor(i/w));
}
let checks=0,ex=[];
for(const q of [2,4,8,16,32,64,128,256])for(let s=1;s<=400;s++){
 const T=build(q,s);if(new Set(T).size!==s||cost(T,q)!==exact(q,s))throw Error([q,s]);checks++;
}
for(const q of [2,4,8,16]){
 let count=0;
 for(let mask=1;mask<65536;mask++){
  const T=[];for(let i=0;i<16;i++)if(mask>>i&1)T.push(i);
  if(cost(T,q)<exact(q,T.length))throw Error(["lower",q,mask]);count++;
 }
 ex.push(count);
}

if(checks!==3200||ex.join()!=="65535,65535,65535,65535"||cost(build(8,4),8)!==9)throw Error("fixture");
console.log({checks,lowerChecks:ex.reduce((a,b)=>a+b,0)});
```
