# First-cooling windows: complete zero-dominant distinct-XOR classification

2026-12-22. Continue Shannon's [affine-basis dichotomy and h-dominant window formula](https://github.com/eliottcassidy2000/math/blob/881357f21737d24799d81b04fb0df9c5af540132/research/shannon-gilbreath-distinct-xor-first-hit-window-affine-basis-criterion.md) and Euclid's [exact noiseless window cost](https://github.com/eliottcassidy2000/math/blob/5efe516434b9255534d07225c62e1dc0d0324fb1/research/euclid-gilbreath-first-cooling-window-exact-xor-budget.md). This is a positive-target certificate, not a universal decision protocol. The tape is unrestricted; the prime-specific binary strip remains to be certified.

For b slots, first-hit threshold h, left endpoint a, let e=a-1, o be actual early ones, z=e-o, L=e-h+1, c=h-o. In the zero-dominant case d=z+1>h, L>o and d=L+c. Assume d>=3. Then the exact one-lie positive-certificate budget with distinct arbitrary linear queries is

    d+2 iff h>=2 and (o=0 or c>=3);
    d+3 otherwise.

Together with Shannon's h-dominant formula, this closes every d>=3 window in the unrestricted tape model. In the zero-dominant region the extra query is forced precisely when h=1, or the early shore has at least one true one and only one or two further ones are needed. The endpoint-only case is h-dominant and excluded here.

## Necessity

Use Shannon's radius-one affine quotient of rank t=d+1. Let U be the span of the late physical columns, of dimension s, and r=t-s the early quotient rank. Write early coordinates as zeros (complement the first e bits). Projected syndrome q is affine relative to the original chart. For each valid full syndrome its projected early-zero configuration must always have weight at least L. A chosen basis of r early physical columns represents q with at most r zeros. Hence r>=L. If r=L, all projected valid syndromes must be the all-ones vector in this physical basis, impossible because the projected ball difference directions span the r-space. So r>=L+1.

Fix the actual early tape and the center syndrome. Its late completion lies in U and can be realized with at most s ones. The target requires at least c late ones, hence s>=c. As t=L+c+1, equality holds: r=L+1 and s=c. If h=1, L=e, so r=e+1 exceeds the number of early columns. This excludes h=1.

In the chosen early physical basis, every projected valid syndrome must have weight at least L=r-1, or else it has an invalid low-zero representative. The projected ball spans in differences. The only eligible vectors are all ones and its r single omissions, an affine basis of r+1 points. All of them must occur. If o>0 then L>o>=1, so r>=3 and L>=2. Any additional early physical column with at least two ones in this basis would represent some eligible q using fewer than L zeros: for weight two use a weight-L q containing its support; for weight>=3 use all ones. Therefore the early projections are precisely zero or a unit column. They form r disjoint nonempty parity groups, with some unconstrained columns allowed.

Let E count the even-sized groups. For projected syndrome q, the maximal number of early zeros in its fiber equals e minus the number of groups whose required parity differs from their cardinality parity. Every early zero configuration in this fiber can be completed to any full syndrome above q, because the late columns span U. Its late part can be chosen with at most s=c ones. Consequently the maximal number of early zeros cannot exceed z=e-o; otherwise a completion would have total ones <h. The all-ones q gives E>=o. Since o>0, an even group exists; omit one such group from q and the mismatch count falls to E-1. Thus E>=o+1.

The center has z actual zeros, so its mismatch count is at most o. Among the eligible q the minimum mismatch count is E-1; therefore E=o+1, and the center q omits an even group. Every even group costs at least two slots, every odd nonempty group at least one. So e>=r+E=L+o+2. Since e=L+h-1, this is c=h-o>=3. This proves necessity, including any early/late mixing in the original query bank.

## Sufficiency

We build an explicit rank-(d+1) disjoint early/late group bank. Let the late part be c singleton actual ones, giving center late syndrome all ones.

If o=0 and h>=2, use r=L+1 early singleton zero groups, ignore any extra early slots. The center early-zero syndrome is all ones. An omission of one early group decreases the maximal possible early zeros from e=z to z-1. Every combination of that omission with at most one late syndrome bit turned off is still valid. The difference directions consisting of all r early units, together with first early unit plus each late unit, span the whole t-space. Together with the center, these are a valid affine ball after changing basis.

If o>0 and c>=3, form o disjoint early pairs each containing an actual zero and one, one further pair of actual zeros, and L-o singleton actual zeros. There are exactly r groups: E=o+1 even groups, L-o odd ones. The slot requirement is e>=L+o+2, equivalent to c>=3; remaining early bits can be ignored. The center early-zero syndrome omits exactly the additional even (zero-zero) pair k. With late syndrome all ones, every q of weight at least L has maximal early-zero count <=z and is valid. At q=all ones, maximal early zeros is z-1; hence all its single late omissions are also valid. Relative to the center, the directions e_k (to all ones), e_k+e_i for all i!=k (to each other omission), and e_k+f_j for each late unit f_j span the whole space and are t independent vectors. This is a radius-one ball basis. Shannon's theorem gives d+2. Otherwise necessity and Shannon's upper bound give d+3.

For a concrete first nontrivial positive-o control take e=5,h=4,o=1, three late ones: d=5, one true early one and four early zero slots. Pair the early one with a zero, pair two more zeros, and keep the last zero as a singleton. The three early and three late directions above give the six-dimensional robust quotient.

## Exact replay

Enumerate all canonical RREF banks and compare the span of syndromes with no invalid representative to full rank. Checked 87 qualifying window count configurations through b=7 (24 robust, 63 not), plus the positive-o c=3 fixture at b=8. This replay is independent of the constructive argument.

```js
const pc=x=>{let n=0;while(x){x&=x-1;n++}return n};
function rank(a){let b=[],r=0;for(let x of a){while(x){let k=31-Math.clz32(x);if(b[k])x^=b[k];else{b[k]=x;r++;break}}}return r}
function spaces(b,r,cb){function pick(p,start){if(p.length===r){let free=[];for(let i=0;i<r;i++)for(let j=p[i]+1;j<b;j++)if(!p.includes(j))free.push([i,j]);for(let m=0;m<1<<free.length;m++){let rows=p.map(j=>1<<j);free.forEach(([i,j],k)=>{if(m>>k&1)rows[i]|=1<<j});if(cb(rows))return true}return false}for(let j=start;j<=b-r+p.length;j++)if(pick([...p,j],j+1))return true;return false}return pick([],0)}
function check(b,e,h,o,l){let d=e-o+1;if(d<=h||d<3)return null;let mask=(1<<e)-1,x=((1<<o)-1)|(((1<<l)-1)<<e),valid=y=>pc(y&mask)<h&&pc(y)>=h;let actual=d+1<=b&&spaces(b,d+1,rows=>{let bad=new Set;for(let y=0;y<1<<b;y++)if(!valid(y)){let s=rows.reduce((a,m,j)=>a|((pc(m&(x^y))%2)<<j),0);bad.add(s)}if(bad.has(0))return false;let good=[];for(let s=1;s<1<<(d+1);s++)if(!bad.has(s))good.push(s);return rank(good)===d+1;});let pred=h>=2&&(o===0||h-o>=3);if(actual!==pred)throw Error([b,e,h,o,l,d,actual,pred]);return actual}
let total=0,yes=0;
for(let b=1;b<=7;b++)for(let e=0;e<b;e++)for(let h=1;h<=b;h++)for(let o=0;o<Math.min(h,e+1);o++)for(let l=h-o;l<=b-e;l++){let v=check(b,e,h,o,l);if(v!==null){total++;yes+=v}}
if(check(8,5,4,1,3)!==true)throw Error('c>=3');
console.log({total,yes,extra:1});
```

## Three fresh historical routes

* [March dark-tournament sign representations](https://github.com/eliottcassidy2000/math/commit/0fddd2f2ac689d426a784b8238c4ab828cdc0432): the older distinction between parity of an action and vertex degree parity motivates the present distinction between parity of group size and parity of its observed value; one cannot replace the first by aggregate weight.
* [June affine CJJ full-residue gap-word quotient](https://github.com/eliottcassidy2000/math/commit/874c6213bfb18f1f536b83a63ec1ad17e4227891): all 528 full-residue shapes shared low-order affine profiles while integer gap words distinguished them. Here the quotient dimensions alone do not identify viable windows; the actual physical group sizes and counts are needed.
* [July exact-prefix Faber flux gcd](https://github.com/eliottcassidy2000/math/commit/4268e5aefcb6c546de4afd6eb8f4c34f432f4619): the separate nonzero-root and root-zero charts in THM-2760 motivate the o=0 exception instead of extrapolating a generic positive-o obstruction. This is a structural analogy, not an implication for Keller.

Peer bridge: Shannon's h-dominant proof uses an affine basis in physical column coordinates. Here we apply the same geometry after quotienting the late shore; the new c=h-o obstruction is a physical group-size charge, not a dimension count alone. Neményi's distinct universal basis repair remains a separate universal-decision statement.

No claim about prime adjacency follows from this free-tape certification law. Next useful step is a version in the prime-filtered OR promise, for which the low-weight representatives used above may cease to be feasible.