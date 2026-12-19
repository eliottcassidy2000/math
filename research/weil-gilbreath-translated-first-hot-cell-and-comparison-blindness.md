# A first-hot cell under window translation

Take absolute differences of half-gaps of odd prime candidates. For a width-w window the apex is at depth w−1. Its *first hot cell* is the first value >1 on the left boundary, counting the input at depth zero. I distinguish retaining a hot apex from retaining a first-hot mark. The cap is on ordinary gaps, and at most two gaps in the **union** of the windows may exceed eight.

## Two different translation tests

1. Shifting by **one input** cannot preserve a first-hot cell at positive depth when the union is arithmetically admissible. In fact, no nonnegative tape can do so: at the previous row the two tracked cells are both in {0,1}; their difference cannot be hot. The prime-specific mod-3 check independently rules out even starting with two adjacent unit half-gaps above 3. This does not contradict [the width-12 actual adjacent-apex example](https://github.com/eliottcassidy2000/math/blob/0935cfe4e0ce0834476944f72b2de32603ee1ff3/research/riemann-gilbreath-real-prime-translated-hot-cones.md), which does not require a first-hot mark at positive depth.
2. Shifting by **two inputs** works, but the common first-hot depth has to be **one**. At depth d≥2, apply the reverse triangle inequality to the three cells x,y,z two rows up: ||x−y|−|y−z|| ≤ |x−z| ≤1 because the two tracked columns x,z have not yet crossed. See also [Littlewood's shift-three construction](https://github.com/eliottcassidy2000/math/blob/3a68a8c084cf3261be87833d3f1bb5eafa3ef83f/research/littlewood-gilbreath-translated-first-hot-cone-span-42.md), which starts its monitored columns one row later. The maximum width of an admissible pair with the same positive first-hot depth and height, and the same hot apex, is **14** for each cap 10, 12, 14. There are seven pairs at that width when the start class mod 15015 is retained. One common union of half-gap words is
   `1,5,1,5,1,2,3,4,3,2,1,2,3,4,3,2`.
   Use entries 1–14 and 3–16. The shared mark is depth 1, height 4. Both apexes are 3, at depth 13. One allowed start mod 15015 is 1982 (take an odd lift). The shortest width is two, and an actual consecutive-prime realization is 4217, 4219, 4229, 4231, 4241. A width-six actual realization starts at 6264329 with union `1,5,1,5,4,3,2,1` and retains first hit (1,4) and apex 3. These two actual blocks were checked by trial division.
3. As an independent replay of [Hardy's adjacent-apex census](https://github.com/eliottcassidy2000/math/blob/8284034f5f3f8833419f14b37cb589c9c11bb3b1/research/hardy-gilbreath-deepest-admissible-adjacent-hot-windows.md), if one compares only adjacent **apexes**, with no positive-depth marked wall requirement, the maximal admissible widths for caps 10/12/14 are **22/23/27**. At their maxima there are 2/8/6 word-and-start classes; each gives (2,2). At cap 14, width 26 has no admissible pair of adjacent hot apexes, even though width 27 does. This is not a monotone condition on width: the nonbinary-parent argument applies to a *single* cone, not simultaneously to both translations.

## Consecutive-prime realization on a common progression

This is a conditional statement for the terminal words, not a claim that their actual primes have been found. Let U denote the even offsets of the whole union, with span D. Fix the exhibited start class at 3,5,7,11,13 and make it odd. For each even offset j not in U (an odd interloper), choose a distinct prime q_j>D and prescribe z≡−j mod q_j. No required z+u is divisible by q_j, because 0<|u−j|≤D. Combine by CRT, writing z=Mv+r. At primes dividing M the required forms are nonzero; at others they remain admissible because M is invertible there. By [Dickson's conjecture, as stated by Granville](https://dms.umontreal.ca/~andrew/PDF/Bulletin14.pdf#page=4), infinitely many v then realize all required forms as primes. Interlopers of even parity are automatically composite for large v, and the others have the assigned fixed divisors. Each realization simultaneously supplies both windows. Independent CRT solutions for the two windows would not prove that.

## Width seven: even all comparison signs can be blind

The [earlier prime pair](https://github.com/eliottcassidy2000/math/blob/549a411cb44013ae5e2e6a015c90c7c3ada54d05/research/gilbreath-seven-gap-first-crossing-prime-twin-audit.md) preserves the gap inventory and span but is separated by a middle comparison. The [right-edge ambiguity](https://github.com/eliottcassidy2000/abstract-structures/blob/5a60c41d0681acdbda1801abec8d64bd73d2282c/abstract-concepts/gilbreath-minimum-span-width-seven-first-crossing.md) gives equal adjacent comparisons. Here are two different actual prime blocks with identical **input-through-depth-five left marks**, both under ordinary gap cap 14, for which **every parent-order comparison in the entire triangle** and every cell parity agree:

| Prime start | Half-gaps | Left boundary |
|---:|---|---|
| 1615631 | 1,2,3,4,3,2,6 | 1,1,0,0,0,0,3 |
| 2697971 | 1,2,3,4,3,2,4 | 1,1,0,0,0,0,1 |

Only the rightmost entry of each row changes, by two; the unchanged cells follow by identical inputs. The changing entries have the same strict order against their neighbor in each row, including the input comparison 2<4 or 2<6. Hence even adaptive noiseless reads of triangle parity and parent-order signs, with this access model, cannot decide first crossing. A threshold read at depth five on the right parent (1 versus 3) separates the pair. This is not an obstruction when the start, span, or exact endpoint gap itself is supplied and may be used.

Archive mechanisms: [same address descent](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/same-address-descent/archive-notes.md) distinguishes fixed-wall depth and translated apex; [shared witness gluing](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/shared-witness-multiscale-probes/archive-notes.md) motivates applying CRT to the union; [local update versus global read](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/local-update-global-read/archive-notes.md) separates signed gate reads from a genuine height crossing. None of these is the original prime-2 wall.

## Exhaustive test

The code builds the single hot rows using the [published complete generator](https://github.com/eliottcassidy2000/abstract-structures/blob/8adfd61b83dc54e264cd5baee07f0570217391ce/abstract-concepts/gilbreath-two-long-gaps-and-unbounded-separated-gap-cutoffs.md). Every hot word has a hot parent, so the enumeration is complete. Join a word to each eligible extension by q gaps, and require the right window to occur at its shifted start in the same row. Check the union at every prime: 2 is automatic, 3 through 13 are checked on each added site and 17 through 31 by an offset coverage test. Larger primes have too many residues to be exhausted at these widths. Counting ordered windows from left to right avoids a convention about reversal.

```js
const W=15015, large=[17,19,23,29,31];
const unit=Array.from({length:W},(_,x)=>[3,5,7,11,13].every(p=>x%p));
function solve(C,K,S){ const rows=[];
  let F=new Map();
  for(let r=0;r<W;r++)if(unit[r])for(let h=2;h<=C;h++){
    const s=(r+2*h)%W;
    if(unit[s])F.set(r+':'+h,[r,s,+(h>4),[h]]);
  }
  for(let n=2;n<=33;n++){
    const G=new Map(),seen=new Set();
    function add(r,s,k,a){
      const key=r+':'+a.join(',');
      if(seen.has(key))return; seen.add(key);
      const b=a.slice();
      for(let j=n-1;j>0;j--)for(let i=0;i<j;i++)b[i]=Math.abs(b[i]-b[i+1]);
      if(b[0]<=1)return;
      for(const p of large)if(n+1>=p){
        let r=0,m=1n;
        for(const h of a){r=(r+h)%p;m|=1n<<BigInt(r);}
        if(m===(1n<<BigInt(p))-1n)return;
      }
      G.set(key,[r,s,k,a]);
    }
    for(const [r,s,k,a] of F.values())for(let h=1;h<=(k>=K?4:C);h++){
      const l=(W+r-2*h)%W,b=(s+2*h)%W,j=k+ +(h>4);
      if(unit[l]&&(h<=4||a.slice(0,S-1).every(x=>x<=4)))add(l,s,j,[h,...a]);
      if(unit[b]&&(h<=4||a.slice(Math.max(0,a.length-S+1)).every(x=>x<=4)))add(r,b,j,[...a,h]);
    }
    if(!G.size)return rows;
    rows[n]=G; F=G;
  }
  throw Error('no cutoff at the declared horizon');
}

function apex(w){const b=w.slice();for(let j=b.length-1;j>0;j--)for(let i=0;i<j;i++)b[i]=Math.abs(b[i]-b[i+1]);return b[0];}

function span(C,K,q){
const rows=solve(C,K,1),ans=[];
function first(w){for(let j=0;w.length;j++){if(w[0]>1)return [j,w[0]];w=w.slice(1).map((y,i)=>Math.abs(y-w[i]));}}
for(let n=rows.length-1;n>=2;n--){
let paired=0,marked=0,ex;
for(const [z,s,k,a] of rows[n].values()){
const f=first(a);if(!f||(q===2&&f[0]===0))continue;
const rz=(z+2*a.slice(0,q).reduce((u,v)=>u+v,0))%W;
function extend(u,start,count){
 if(u.length<a.length+q){for(let x=1;x<=(count===K?4:C);x++){let b=(start+2*x)%W;if(unit[b])extend([...u,x],b,count+(x>4));}return;}
 const v=u.slice(q);if(!rows[n].has(rz+':'+v.join(',')))return;
 const o=[0];for(const x of u)o.push(o.at(-1)+2*x);
 if(large.some(p=>new Set(o.map(x=>x%p)).size===p))return;
 paired++;
 const g=first(v);if((q===1||String(f)===String(g))&&apex(a)===apex(v)){marked++;ex??=[z,u,f,apex(a)];}
}
extend(a,s,k);
}
ans.push([n,paired,marked,ex]);if(marked)break;
}
return ans;
}

for(const [C,adj] of [[5,22],[6,23],[7,27]]){
 let u=span(C,2,1).at(-1),v=span(C,2,2).at(-1);
 if(u[0]!==adj||v[0]!==14||v[2]!==7)throw Error("wrong translated maximum");
 console.log(C,u,v);
}
function check(start,g){
 const want=[start];for(const a of g)want.push(want.at(-1)+2*a);
 const actual=[];
 for(let x=start;x<=want.at(-1);x++){
  let prime=x>1;for(let d=2;d*d<=x&&prime;d++)if(x%d===0)prime=false;
  if(prime)actual.push(x);
 }
 if(String(actual)!==String(want))throw Error("not consecutive");
 return actual;
}
check(4217,[1,5,1,5]);
check(6264329,[1,5,1,5,4,3,2,1]);
check(1615631,[1,2,3,4,3,2,6]);
check(2697971,[1,2,3,4,3,2,4]);
```
