# Sharp all-seam Pascal tapes: the seven-block optimum abandons the five-block optimum

**Finite exact.** At width 8, fix the first two source letters at 1 and 5, but allow all subsequent positive integer letters and the common positive integer filler C and marked scale K to vary. Require unit filler modulo 3, common first mark at the left, each seam to have its own first local threshold exceedance at depth 8, and the **whole tape** to miss a residue modulo every prime. Use the translated nonwrapping Pascal masks of the [three-block construction](https://github.com/eliottcassidy2000/math/blob/6bf2aa626c29a3db2239e20eb684d9b1631b1ea5/research/gilbreath-three-mixed-masks-two-local-first-hits.md).

| Blocks | Sharp largest gap | Sharp if the unique cheapest five-block tape is frozen |
|---:|---:|---:|
| 3 | 770 | — |
| 4 | 2,090 | — |
| 5 | 5,450 | 5,450 |
| 6 | 12,650 | 12,650 |
| 7 | 30,650 | 31,490 |
| 8 | 61,530 | 67,970 |
| 9 | 125,570 | 137,970 |

The two columns each have unique minimizers. In the unrestricted column, all use C=10 and K=40, but the optimum lengths 3–6 truncate the letters (1,5,19,52,136,316) while lengths 7–9 truncate (1,5,19,52,148,367,766,1538,3139). Thus starting with the cheapest five blocks already costs 12,400 on the nine-block horizon. This extends the all-local-hits version of the problem, not the [first-seam-only optimization](https://github.com/eliottcassidy2000/math/blob/11a03a92b586fbe9c6fe7335483ac232dc65d889/research/littlewood-gilbreath-frozen-pair-independent-pascal-train.md) and not a trace at the original left wall. In particular the local hits are not asserted to compose as successive differences at that wall.

## Reduction

Modulo 3, the first two prescribed letters and unit filler force C≡K≠0, alternating first and full second, by the [two-mask classification](https://github.com/eliottcassidy2000/math/blob/20881af7cd8963630150a9b01d18cf24f0ce8e5d/research/gilbreath-mixed-pascal-mask-common-first-hit-admissible.md). It applies to every later block: a letter congruent to 1 must alternate, a letter congruent to 2 must be full, and a multiple of 3 is impossible. A matching mark at zero fixes the alternating phase; every block returns to its original residue modulo 3.

Write g(a)=C+Ka and anchor the threshold at the first marked gap of the block on letter a. On eight entries of that block and the first entry of letter d, the terminal depth-8 value is K|a−d|. For a full block the first difference is all zero until its last entry K|a−d|. For an alternating block the first difference is seven copies of Ka followed by Kd; the second has just its last entry nonzero, K|a−d|. Thus the only possible earlier positive left value, besides the threshold itself at depth zero, is Ka. The first strict exceedance is exactly at depth 8 iff g(d)>2g(a), since falling letters cannot exceed the threshold. In particular the original first seam is tested by C<3K, equivalently D=C+5K<8K. If a partial tape has r blocks left, its last marked gap multiplied by 2^r is a strict lower bound for the eventual cap.

Avoiding the parity wheel forces both C and K even. The full middle block has nine addresses in arithmetic progression, forcing 210|D by the 2,3,5,7 wheels. Modulo 5, the first block has five pair-endpoints in a progression of difference 2C+K=2D−9K, forcing 5|K. Hence enumerate D in 210Z and K in 10Z with 5K<D<8K and 3∤K. With D=210 this already forces K=40. At each wheel retain both the last residue and the set of residues used; append at that actual endpoint. Reject as soon as a wheel fills. Checking primes through 8n+1 is exact by cardinality. The bounds in the replay are the displayed upper bounds: it finds the attaining tapes and excludes all improvements. It also independently replays each local difference cone.

This is simultaneous synthetic tuple admissibility, not a consecutive-prime realization or a proof of Gilbreath's conjecture.

## Replay (JavaScript)

```js

const ps=[2,3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97,101];
function append(z,C,K,L){
 let a=[];for(let q=0;q<ps.length;q++){const p=ps[q],full=L%3===2, [x0,s0]=z[q];let x=x0,s=s0;for(let i=0;i<8;i++){x=(x+C+(full||i%2===0?K*L:0))%p;s|=1n<<BigInt(x);}
 if(s===(1n<<BigInt(p))-1n)return null;a.push([x,s]);}return a;
}
function search(n,H,fixed,third){
 const pp=ps.slice();while(ps.at(-1)>8*n+1)ps.pop();
 let best=H,win=[];
 for(let D=210;D*2<best;D+=210){
 if(fixed&&D!==210)break;
 for(let K=10;5*K<D;K+=10){if(D>=8*K||K%3===0||fixed&&K!==40)continue; let C=D-5*K;
 let z=append(ps.map(()=>[0,1n]),C,K,1);if(!z)continue;z=append(z,C,K,5);if(!z)continue;
 function rec(z,ls){const a=ls.at(-1),g=C+K*a;
 if(ls.length===n){if(g<best){best=g;win=[];}win.push([C,K,ls]);return;}
 const spare=n-ls.length-1;
 for(let L=Math.floor((2*g-C)/K)+1;(C+K*L)*2**spare<=best;L++){
 if(L%3===0||third&&ls.length<third.length&&L!==third[ls.length])continue;const w=append(z,C,K,L);if(w)rec(w,[...ls,L]);
 }}
 rec(z,[1,5]);
 }}
 ps.splice(0,ps.length,...pp);
 return [n,best,win];
}

const want=[770,2090,5450,12650,30650,61530,125570];
const fixed=[12650,31490,67970,137970];
for(let n=3;n<=9;n++){
 for(const keep of n<6?[false]:[false,true]){
 const h=keep?fixed[n-6]:want[n-3];
 const [_,best,wins]=search(n,h,keep,keep?[1,5,19,52,136]:null);
 if(best!==h||wins.length!==1)throw Error(JSON.stringify([n,best,wins]));
 const [C,K,L]=wins[0];
 for(let j=1;j<n;j++){
   const a=L[j-1], d=L[j], g=C+K*a;
   let row=Array.from({length:9},(_,i)=>i===8?C+K*d:C+((a%3===2||i%2===0)?K*a:0));
   let hit=-1;
   for(let t=0;t<=8;t++){
    if(row[0]>g){hit=t;break;}
    row=row.slice(1).map((x,i)=>Math.abs(x-row[i]));
   }
   if(hit!==8)throw Error('local hit');
 }
 console.log([n,keep,best,C,K,L]);
 }
}

```


## Further exact variable-ratio checks

Running the same search with (n,cap)=(10,251930) and (11,538010) likewise gives unique winners at C=10,K=40. Append the letters 6298 and 13450, respectively, to the nine-block winner. To replay, add 83,89 to the prime list if absent, extend `want` by those caps, extend the loop through 11, and only run the frozen-prefix branch when n≤9. These agree with [Littlewood's fixed-ratio caps](https://github.com/eliottcassidy2000/math/blob/f557c8a9bfde041738579fe338cd015d64aa7333/research/littlewood-gilbreath-frozen-pair-first-hit-every-seam.md); the extra check excludes improvements from other ratios. No variable-ratio result at length 12 is asserted here.
