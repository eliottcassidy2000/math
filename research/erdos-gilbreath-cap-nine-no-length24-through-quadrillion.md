# Cap-nine depth three: no length 24 through 10^15

Extending [Cauchy's length-25 exclusion](https://github.com/eliottcassidy2000/math/blob/95311a048ff5aabadb0cef5f5635eb9554c54254/research/cauchy-gilbreath-cap-nine-no-length25-through-quadrillion.md), for starts in (41,10^15] the capped third difference row of the consecutive-prime half-gap array cannot have **24 successive strictly positive multiples of three** when every input half-gap of the window is at most 9. Thus the finite ceiling is **23**. Attainment is not claimed.

The mod-1155 wheel yields **132 marked words**; 92 fill all classes mod 13, leaving 40. The selected-site wheel through 41 admits **49,339,606** candidate starts over these 40 rows (row counts, not a claim that all starts are distinct). Continuing the selected-site sieve kills every candidate by a prime at most **883**. The sharp cutoff of this sieve is again 883. For example, start 228290959468961 with marked word 373218487848762678151815123 (phase 1003 modulo 1155 in p/2 coordinates) has a composite at offset 6 with smallest selected-site blocker 883. The enumeration does not check skipped sites.

## Replay

The compact catalog below is the list after filtering by mod 13. To verify completeness, use the linked length-25 catalog routine with argument 24. It is a forward-reachable and backward-word enumeration on states (p/2 mod 1155, last 3 half-gaps); the next gap must keep the previous second difference class mod 3 but change its integer value. The nonzero classes have unconditional wheel cutoffs 9 and 6 per [the three-lane bound](https://github.com/eliottcassidy2000/abstract-structures/blob/c7498d876d22b8edb768f9b46cc3ed1e6b052e29/abstract-concepts/gilbreath-depth-three-positive-cap-nine-wheel-cutoff.md), so only class zero needs this replay.

```js
const rows=[["339336993996993999399969336",1136,357830,359],["984878151815187626784878481",1142,1804761,491],["848781518151876267848784812",1151,2323332,491],["373215181518762678487848123",16,976425,337],["487815181518762678487848123",4,2684993,397],["732151815187626784878481237",19,798910,359],["378151815187626784878481237",13,2173909,853],["878151815187626784878481237",8,2257765,853],["321518151876267848784812373",26,958699,347],["781518151876267848784812373",16,1771014,853],["373218487848762678151815187",178,1769108,787],["373218487848762678151815189",178,1935111,787],["732184878487626781518151873",181,2171376,499],["969396999399939969939963393",212,425937,277],["969396999399939969939963396",212,472009,241],["633969993999399699399633933",227,357795,307],["693969993999399699399633933",221,268211,317],["339336993996993999399969396",751,268176,283],["339336993996993999399969336",751,357806,313],["393369939969939993999693969",754,425966,353],["693369939969939993999693969",751,472021,353],["378151815187626784878481237",838,2172445,467],["781518151876267848784812373",841,1769555,541],["981518151876267848784812373",839,1935603,389],["969396999399939969939963393",982,426012,443],["969396999399939969939963396",982,472013,443],["633969993999399699399633933",997,357825,443],["693969993999399699399633933",991,268211,443],["373218487848762678151815123",1003,958058,883],["373218487848762678151815187",1003,1768597,883],["732184878487626781518151237",1006,798582,439],["732184878487626781518151873",1006,2171238,463],["732184878487626781518151878",1006,2255843,883],["321848784876267815181512373",1013,976134,283],["321848784876267815181518784",1013,2684050,523],["218487848762678151815187848",1016,2323224,547],["184878487626781518151878489",1018,1804844,547],["339336993996993999399969396",1136,268205,347],["393369939969939993999693969",1139,425969,563],["693369939969939993999693969",1136,472044,311]];
const lift=[13,17,19,23,29,31,37,41],tail=[];
for(let p=43;p<=883;p+=2){let b=true;for(let i=3;i*i<=p;i+=2)if(p%i===0){b=false;break}if(b)tail.push(p)}
let total=0;
for(const [word,phase,want,cutoff] of rows){
 const offsets=[0];for(const d of word)offsets.push(offsets.at(-1)+2*Number(d));
 const mask=p=>{let m=new Uint8Array(p);for(const a of offsets)m[(p-a%p)%p]=1;return m;};
 const lo=lift.map(mask), hi=tail.map(mask);
 const mods=[2310];for(const p of lift)mods.push(mods.at(-1)*p);
 const step=lift.map((q,i)=>Array.from({length:q},(_,r)=>Array.from({length:q},(_,j)=>j*mods[i]).filter(a=>!lo[i][(r+a)%q])));
 let n=2*phase%1155;if(n%2===0)n+=1155;
 let count=0,biggest=0;
 function walk(i,x){
  if(i<lift.length){for(const a of step[i][x%lift[i]])if(a+x<=1e15)walk(i+1,a+x);return;}
  for(let p=x;p<=1e15;p+=mods[i]){
   if(p<=41)continue;count++;
   let found=0;
   for(let j=0;j<tail.length;j++){
    const q=tail[j];if(hi[j][p%q]&&(p>q||offsets.some(a=>p+a>q&&(p+a)%q===0))){found=q;break;}
   }
   if(!found)throw Error('candidate '+p);
   biggest=Math.max(biggest,found);
  }
 }
 walk(0,n);
 if(count!==want||biggest!==cutoff)throw Error('row census');
 total+=count;
}
if(total!==49339606||Math.max(...rows.map(x=>x[3]))!==883)throw Error('totals');
```

All arithmetic in this bound is exactly representable as JavaScript integers. The result does not apply to starts beyond 10^15, uncapped input gaps or the left edge at 2.
