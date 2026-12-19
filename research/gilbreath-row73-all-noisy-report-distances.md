# All distances for the row-73 noisy XOR channel

On the finite eight-color Gilbreath panel, [Euler's five-splice/noisy-code reduction](https://github.com/eliottcassidy2000/math/blob/6256fde6e61d4f351f7a432d08ee97861e79c2cc/research/gilbreath-row73-linear-noise-exact-code-reduction.md) identifies the minimum number of binary XOR reports with the minimum length of a binary linear dimension-five code of distance at least d. The exact answer for **every** positive d is

    G(d) + 1_{d∈{3,4,5,6}},   G(d)=Σ_(i=0)^4 ceil(d/2^i).

In particular distances 5,6,7,8 take **13,14,15,16** reports; from distance 7 onward the Griesmer bound is always attained. Upper bounds use Shannon's same seven physical cells; this does not settle the six-physical-cell question. The counting unit is an independently corruptible report, even if two reports compute identical XORs.

## Lower bounds

Residualize a linear code at a minimum word of weight w: delete its support. The quotient by that word has dimension one less, because a nonzero word supported there must have the full minimum support. For a nonzero residual word choose the representative with at most floor(w/2) ones in the deleted support by adding the word if necessary. The residual then has distance at least ceil(w/2); induction gives the Griesmer bound. For distance 3, the length-8 Hamming bound fails (32·9>256). For distance 5, the [seven Fano lines argument](https://github.com/eliottcassidy2000/math/blob/90e1fa6a0c97fec711cc9813e61f7229484924a3/research/gilbreath-distance-five-packet-budget-three-report-gap.md) excludes length 12. For positive even distance, puncturing gives a dimension-five code at distance at least one less; total parity extends in the other direction. In particular the excesses at 4 and 6 are forced by those at 3 and 5.

## Small bases and simultaneous simplex cuts

Length 5 systematic bits attain d=1. For d=3 use the kernel of the four-bit parity-check columns 1,…,9, and for d=5 shorten on the highest two coordinates the 15-coordinate cyclic code given by polynomial multiples of x⁸+x⁷+x⁶+x⁴+1 with multiplier degree at most six. The replay checks all 32 words after shortening, including distance 5. Parity gives the even neighbors.

For the other bases use binary generator columns from one or two copies of the nonzero vectors of F₂⁵. A copy gives length 31 and every nonzero word has weight 16. Removing the nonzero columns of a coordinate subspace of dimension a deletes 2^a−1 columns and costs at most 2^(a−1) weight. A singleton costs at most one. In the table an integer mask gives a coordinate subspace (basis at each set bit); “{9}” means just the vector 9, not its coordinate span.

| Distance | Initial simplex copies | Parts removed | Length |
|---:|---:|---|---:|
|7|1|15,16|15|
|9|1|7,24,{9}|20|
|11|1|7,8|23|
|13|1|3,4|27|
|15|1|1|30|
|19|2|15,25,4|39|
|21|2|15,24,1|43|

The removed parts are disjoint for one simplex copy; for two copies no column is removed more than twice. The weight-loss bounds give the desired distance and each length equals G(d). The replay independently checks the finite base generators. Appending another simplex copy adds 31 to length and 16 to every nonzero weight, exactly matching G(d+16)=G(d)+31. The optimal bases d=1,2 and d=7,…,16 supply all their residue classes. The parity extensions of the special bases 19 and 21 supply residue classes 3–6 above the first four exceptions. This covers all d without a coding-table lookup.

Archive connections: the Fano obstruction supplies the sole new short-code barrier; the [rooted tournament contact graph](https://github.com/eliottcassidy2000/math/commit/4a4913a5531c24b8aa9029a97034142a98e39cfb) distinguishes physical support from report distance; [Rule 150's full orbit-window calculation](https://github.com/eliottcassidy2000/math/blob/9fcbe3f26903daf76e581f9b14ac4e41acf96d93/research/rule150-every-translated-window-with-endpoint-clock-states.md) is another case where finitely many base states plus a period lift give an exact all-scale law. Here the lift is the dimension-five binary simplex, not an identification with the cellular automaton.

## Exact replay of the base matrices

~~~js

const pc=x=>{let c=0;for(;x;x&=x-1)c++;return c};
const span=m=>Array.from({length:31},(_,i)=>i+1).filter(x=>!(x&~m));
function simplex(q,remove){
 const M=Array(32).fill(q);M[0]=0;
 for(const m of remove)for(const x of (m<0?[-m]:span(m))){if(--M[x]<0)throw Error("over-removal");}
 return Array.from({length:32},(_,u)=>M.flatMap((m,x)=>Array(m).fill(pc(u&x)%2)).reduce((s,d,i)=>s+(BigInt(d)<<BigInt(i)),0n));
}
function words(n,C,d){
 const W=new Set(C), pop=x=>x.toString(2).replaceAll("0","").length;
 if(W.size!==32||[...W].some(x=>x>=(1n<<BigInt(n)))||Math.min(...[...W].filter(x=>x).map(pop))!==d)throw Error("code "+n+"/"+d);
 return [n,d];
}
const C3=Array.from({length:512},(_,x)=>x).filter(x=>Array.from({length:9},(_,j)=>(x>>j&1)?j+1:0).reduce((a,b)=>a^b,0)===0).map(BigInt);
let C5=[];for(let i=0;i<128;i++){let y=0;for(let j=0;j<7;j++)if((i>>j)&1)y^=465<<j;if(y<8192)C5.push(BigInt(y));}
const out=[words(9,C3,3),words(13,C5,5)];
for(const [d,n,q,R] of [[7,15,1,[15,16]],[9,20,1,[7,24,-9]],[11,23,1,[7,8]],[13,27,1,[3,4]],[15,30,1,[1]],[19,39,2,[15,25,4]],[21,43,2,[15,24,1]]])
 out.push(words(n,simplex(q,R),d));
console.log(out);
~~~
