# Four Pascal blocks with three local first hits: exact width-eight caps

**Finite exact.** The first two blocks are alternating on letter 1 and full on letter 5, with common positive even filler C and letter scale K, and 3∤C. Let the third and fourth letters and nonwrapping Pascal masks vary. Require a first strict exceedance over the initial gap at depth 8 at each of the first three block origins, and joint admissibility of all 33 offsets. The sharp maximum gap is **2090** for an alternating last block and **3990** for a full last block. The unique winners (C,K,third letter,fourth letter) are respectively **(10,40,19,52)** and **(230,80,19,47)**; both have alternating third block. If the first three blocks are frozen to the [770 optimum](https://github.com/eliottcassidy2000/math/blob/df96cd36aec1be779a7acb937f48a93755b7e438/research/gilbreath-three-mixed-pascal-blocks-sharp-770.md), the full-last minimum is instead **5250** (letter 131). Thus minimizing the prefix loses for the full ending, even when three local hits are required. This extends the [exact three-block menu](https://github.com/eliottcassidy2000/abstract-structures/blob/5a3184504b62f62d80c7deb72bd0d26b418f0723/concepts/guarded-computation/gilbreath-third-pascal-letter-exact-wheel-and-sharp-width-eight.md), not the independent train optimization that requires only the original hit.

## Reduction

In the mod-3 wheel each allowed block returns to its start. Its starting residue is 2 in filler units. A proper mask needs alternating steps −1,+1, beginning on a mark; a full mask needs step zero. Thus K=C mod 3, and a letter is 1 mod 3 for alternating and 2 mod 3 for full. This classification is reapplied at the third seam without resetting the start. The full second block forces 5 and 7 to divide C+5K. Then 5 divides C, and the first block's five even-index addresses are successive multiples of K mod 5, forcing 5|K. In particular C,K are multiples of 10.

For a block of letter v followed by a block beginning with a mark of letter w, its local left reads after the initial C+Kv are Kv or 0 at depth one, then zeros through depth seven, then K|w−v| at depth eight. For an alternating row its first-difference row is constant Kv except at the last entry, which is Kw; for a full row its first-difference row is zero except possibly at that last entry. Positivity of w rules out a downward jump larger than C+Kv. Writing the last two letters as a,d, the three hit tests therefore reduce to C<3K, (a−10)K>C, (d−2a)K>C. In particular a≥11 and d≥23, and the largest gap is C+dK. All prime tests beyond 31 follow from the 33-position bound.

## Portable exact replay

```js
const P=[2,3,5,7,11,13,17,19,23,29,31];
const block=(C,K,a,s)=>Array.from({length:8},(_,i)=>C+(s||i%2===0?a*K:0));
function bad(g){
  return P.some(p=>{let v=0,m=1;for(const x of g){v=(v+x)%p;m|=1<<v;}return m===(1<<p)-1;});
}
const best=[2090,3990], W=[[],[]], frozen=[];
for(let K=10;2+23*K<=5250;K+=10)
for(let C=10;C+23*K<=5250&&C<3*K;C+=10){
  if(C%3===0||(C-K)%3||(C+5*K)%7)continue;
  const first=block(C,K,1,0).concat(block(C,K,5,1));
  if(bad(first))continue;
  for(let a=11;C+2*a*K<5250;a++){
    if(a%3===0||(a-10)*K<=C)continue;
    const B=first.concat(block(C,K,a,a%3===2));
    if(bad(B))continue;
    for(let s=0;s<2;s++){
      const f=s===1&&C===10&&K===40&&a===19;
      for(let d=2*a+1;C+d*K<=(f?5250:best[s]);d++){
        if(d%3!==s+1||(d-2*a)*K<=C||bad(B.concat(block(C,K,d,s))))continue;
        if(C+d*K<=best[s])W[s].push([C,K,a,d]);
        if(f)frozen.push(d);
      }
    }
  }
}
if(JSON.stringify(W)!=='[[[10,40,19,52]],[[230,80,19,47]]]'||String(frozen)!=='131')throw Error('optima');
for(const [[C,K,a,d],s,z,want] of [
  [W[0][0],0,12971597741,[160,560,1320]],[W[1][0],1,243044551,[320,1120,2240]]
]){
  const g=[1,5,a,d].flatMap((v,j)=>block(C,K,v,j===1||j===3&&s));
  let u=0;const offsets=[0];for(const v of g)offsets.push(u+=v);
  if(P.some(p=>offsets.some(x=>(x+z)%p===0)))throw Error('origin');
  for(let j=0;j<3;j++){
    let h=g.slice(8*j,8*j+9),r=[];
    while(h.length){r.push(h[0]);h=h.slice(1).map((v,i)=>Math.abs(v-h[i]));}
    if(r.findIndex(x=>x>r[0])!==8||r[8]!==want[j])throw Error('first hit');
  }
}
```

These are three separately anchored first hits, not three first hits from one origin. The prime wheels establish admissibility only.
