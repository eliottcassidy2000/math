# First prime in each stable lane of the synchronized common-tail splice

[Allowing both fixed ends to vary](https://github.com/eliottcassidy2000/math/blob/1f2c5702b905f0d1daa1bb15ea0ea926c297b061/research/chan-pak-common-tail-spliced-sevenfold-rays-all-odd-classes.md) gives synchronized exact rays in all four odd classes modulo 8. The following are the smallest prime values in their **stable** lanes (spacer r≥3), across all fixed endpoints, not just the previously displayed families.

| Lane | p | 7p | r | S,B | u;v | partner u;v |
|---:|---:|---:|---:|---|---|---|
| 1 | 97 | 679 | 3 | 11,9 | 1;1010 | 1;1100110 |
| 3 | 283 | 1981 | 3 | 35,3 | 101;100 | 111;101110 |
| 5 | 5333 | 37331 | 3 | 665,13 | 10011;101110 | 100011;11011110 |
| 7 | 6263 | 43841 | 4 | 391,7 | 10001;10010 | 10111;1001000 |

With the separate condition that both displayed orders use the same number of reversed arcs, and allowing r≥1, Abel's already constructed 1879→13153 at seven marks is the **first integer pair**, prime or composite, in this synchronized splice family.

## Finite certification with no artificial endpoint cutoff

Normalize u to start and end at 1, v to start at 1 and end at 0, or be empty. Inactive initial zeros and trailing ones do not affect H; zeros immediately beside the spacer can be absorbed into it. Normalize both sides to use the same r: the normalized slopes are odd, so an exact ratio of 7 forces equal shifts of the normalized spacer origins.

Write U=val₂(u) and A=1+W(v) with the zero positions of v read least-significant-first. Then S=UA, B=H(u)+H(v)−U. Conversely every positive odd U,A gives exactly one normalized pair of fixed words. Therefore for each slope all endpoint possibilities are its ordered odd divisor pairs, and matching rays are keyed by (S,B) and (7S,7B), rather than by counts at one selected r.

The key bound is B≥2−S since H(u),H(v)≥1 and U≤S. Consequently p≥(2^r−1)S+2. To certify the four prime minima simultaneously, p≤6263 and r≥3 imply 7S≤6261. To certify the equal-budget minimum, p≤1879 and r≥1 imply 7S≤13139. A single finite table up to 13139 covers both. Prime testing below uses trial division only on these small candidate values.

```js
function h(w){let p=0,H=1,last=0;
  for(const ch of w){const b=+ch;if(!b)H+=p+last;p=2*p+b;last=b;}
  return H;
}
function suffix(A){let w="";for(let z=A-1;z;z=Math.floor(z/2))w+=z%2?"0":"1";return w;}
function prime(n){if(n<2)return false;for(let j=2;j*j<=n;j++)if(n%j===0)return false;return true;}
const m=new Map(),limit=13139;
for(let A=1;A<=limit;A+=2){
  const v=suffix(A),F=h(v);
  for(let U=1;U*A<=limit;U+=2){
    const u=U.toString(2),S=U*A,B=h(u)+F-U,k=S+":"+B;
    if(!m.has(k))m.set(k,[]);
    m.get(k).push({S,B,u,v,marks:(u+v).replaceAll("0","").length});
  }
}
let best=[Infinity,Infinity,Infinity,Infinity], equal=Infinity;
for(const xs of m.values())for(const x of xs){
  const {S,B}=x,ys=m.get(7*S+":"+7*B)||[];
  if(ys.some(y=>y.marks===x.marks))equal=Math.min(equal,2*S+B);
  if(!ys.length)continue;
  for(let r=3;S*2**r+B<=6263;r++){
    const p=S*2**r+B;
    if(prime(p))best[(p%8-1)/2]=Math.min(best[(p%8-1)/2],p);
  }
}
if(best.join()!=="97,283,5333,6263" || equal!==1879)throw Error([best,equal]);
```

This is an order-independent bound on word lengths **inside the fixed-spacer grammar**. It is not a lower bound on the least exact prime pair realizable by unrelated tournaments, nor a claim about the minimum feedback arc count of any board.
