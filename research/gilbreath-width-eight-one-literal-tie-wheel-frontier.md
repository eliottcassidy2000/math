# The width-eight cubic wheel, with exactly one actual tie

Keep the minimum-price **frozen** cubic reference, orient the tape by reflection so its majority comparisons are increasing, and count literal zero comparisons before assigning their virtual signs. If exactly **one comparison in the whole triangle** may be a tie, there are two different sharp answers:

| Which tie is permitted? | Sharp span | Tied comparison (row, zero-based column) | Increasing prime-unit gaps |
|---|---:|---|---|
| Any one site; at least one genuine minority reversal | **446** | **(2,0)**, majority | 8,10,12,18,30,56,112,200 |
| One minority site, with all other comparisons strict | **462** | **(4,0)**, minority | 2,4,8,16,30,56,120,226 |

Each is unique up to reflection. The first retains all three genuine minority reversals; the second retains two. Its normalized frozen reference is exactly the reference of the [known consecutive-prime witness](https://github.com/eliottcassidy2000/math/blob/b92016c9200f798ceced0f7c8e2beb813d253ecb/research/fermat-gilbreath-three-sign-cubic-weak-prime-realizations.md), and the two leading gaps 2,4 stay unchanged. The known span-96 prime window had **one tied minority label but 13 actual ties**; it therefore remains the sharp answer if only the minority tie is charged and additional majority ties are free. The [one genuine reversal at span 220](https://github.com/eliottcassidy2000/math/blob/5debe1e6fa443c60de5ff1afe401f941fe3f7da2/research/gilbreath-weak-cubic-exactly-one-reversal-wheel.md) is a different stratum.

## The low-tie frontier

The table records exact minima for *exactly* the indicated number of literal ties, not just favored addresses. A dash at zero for two reversals means impossible by definition; all listed numbers have an actual wheel-admissible tape.

| Literal ties | 0 | 1 | 2 | 3 | 4 | 5 | 6 | 7 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Three genuine reversals | 602 | 446 | 348 | 274 | 270 | 210 | 248 | 476 |
| Two genuine reversals | — | 462 | 390 | 296 | 238 | 230 | 186 | 126 |

In particular the best span *with three genuine reversals and ties allowed* is **210**, at five literal ties. The increasing tape has gaps (6,6,6,8,12,22,50,100). Its span is even smaller than the optimal one-reversal tape. Thus the number of live reversals by itself does not price the gap pattern. The finite bound here is exact because every displayed optimum is below the scan cap, and no other tie count has a three-reversal competitor below 210.

## Exhaustion and prime check

The first three signed comparison rows are nonnegative in either admissible reference. Write their lower starts as x>0,y≥0,l≥0 and their third-row entries as a,b,c,d,e≥0, all in half-gap units. Three inverse prefix sums give an exhaustive parametrization, with half-span
```
8x+28y+56l+35a+20b+10c+4d+e.
```
Hence a cutoff on span bounds every parameter without a hidden gap cap. Above row three, take actual absolute differences, and test the four increasing-orientation references: row-four negatives either {0,3} or {1,2}; row-six negative either 0 or 1. A zero can fit either label, but an actual nonzero sign cannot change. Nine even-prefix offsets can exhaust only 3,5,7 among odd primes. The sieve tests those three plus automatic parity. In particular this keeps [prime-tape supply distinct from the permitted palette](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-affine-gap-palette-versus-short-interval-supply.md).

The two shortest exact-one-tie tapes and their reflections have **4, 7, 13, 13** all-prime endpoint matches through 10⁹ (last endpoint cutoff), and **none is consecutive**. Their best respective realizations contain 12, 17, 14, 14 extra primes. This is an exclusion for the four fixed minimal templates in a finite range, not an exclusion of the full one-tie family.

### Exact replay

```js
const n=301;
const mask=[[0,3],[1,2]].flatMap(p=>[0,1].map(r=>[...p.map(j=>"4:"+j),"6:"+r]));
const by={}, pre={},global={}, table={},census={};
const inv=(a,x)=>[x,...a.map(v=>x+=v)];
const rsum=a=>a.reduce((t,j)=>t+j,0);
function wheel(s){let a=[0];for(let v of s)a.push(a.at(-1)+2*v);let w=[3,5,7].map(p=>Array.from({length:p},(_,i)=>i).filter(t=>a.every(y=>(t+y)%p)));return w.some(a=>!a.length)?null:[a,w]}
function upd(t,k,span,rec){let a=t[k];if(!a||span<a[0])a=t[k]=[span,[]];if(span===a[0])a[1].push(rec);}
for(let a=0;35*a<=n;a++)for(let b=0;35*a+20*b<=n;b++)for(let c=0;35*a+20*b+10*c<=n;c++)for(let d=0;35*a+20*b+10*c+4*d<=n;d++)for(let e=0;e+35*a+20*b+10*c+4*d<=n;e++){
 const u=[a,b,c,d,e];let cur=u.slice(),pos=[],neg=[],z=[];
 for(let r=3;r<=7;r++){
  for(let j=0;j<cur.length;j++)if(r===3&&!cur[j])z.push("3:"+j);
  if(r===7)break;
  let next=[];for(let j=0;j+1<cur.length;j++){let v=cur[j+1]-cur[j];(v<0?neg:v>0?pos:z).push((r+1)+":"+j);next.push(Math.abs(v));}cur=next;
 }
 const tests=mask.map((m,i)=>({i,m,t:m.filter(v=>z.includes(v))})).filter(({m})=>neg.every(v=>m.includes(v))&&m.every(v=>!pos.includes(v)));
 if(!tests.length||!neg.length)continue;
 for(let l=0;56*l+35*a+20*b+10*c+4*d+e+8<=n;l++)for(let y=0;56*l+28*y+35*a+20*b+10*c+4*d+e+8<=n;y++)for(let x=1;56*l+28*y+8*x+35*a+20*b+10*c+4*d+e<=n;x++){
  const U=inv(u,l),V=inv(U,y),s=inv(V,x),early=[...U.map((v,j)=>v?null:"2:"+j),...V.map((v,j)=>v?null:"1:"+j)].filter(Boolean),zz=z.concat(early);
  const span=2*rsum(s), w=wheel(s);
  for(let {i,t,m} of tests){
   if(w){const key=neg.length+':'+zz.length;upd(table,key,span,[i,s,zz]);census[key]=(census[key]??0)+1;}
   if(zz.length===1){
    const key=zz[0];upd(pre,key,span,[i,s]);
    if(w)upd(by,key,span,[i,s,w]);
   }
   if(t.length===1&&neg.length===2&&w)upd(global,t[0],span,[i,s,w,zz]);
  }
 }
}

for(const [k,m] of Object.entries({"2:1":462,"3:0":602,"3:1":446,"3:2":348,"3:3":274,"3:4":270,"3:5":210,"2:4":238,"2:5":230,"2:6":186,"2:7":126,"2:13":96}))
 if(table[k]?.[0]!==m)throw Error("frontier "+k);
if(by["2:0"]?.[1].length!==1||by["4:0"]?.[1].length!==1)throw Error("uniqueness");
```

The independent segmented endpoint/interior replay:

```js
function run(max){
 const G=[[8,10,12,18,30,56,112,200],[2,4,8,16,30,56,120,226]];
 const T=G.flatMap(g=>[g,g.slice().reverse()]).map(g=>{
 const O=[0]; for(let a of g)O.push(O.at(-1)+a);
 const R=Array.from({length:105},(_,i)=>2*i+1).filter(t=>O.every(o=>[3,5,7].every(p=>(t+o)%p)));
 return {g,O,R,hits:0,clean:0,min:1e8};
 });
 const all=[];for(let p=3;p*p<=max;p+=2)if(!all.some(q=>p%q===0))all.push(p);
 const block=1<<20;
 for(let lo=3;lo<=max;lo+=2*block){
  const hi=Math.min(max,lo+2*(block+256)-2), C=new Uint8Array(1+((hi-lo)>>1));
  for(let p of all){if(p*p>hi)break;let q=Math.max(p*p,Math.ceil(lo/p)*p);if(q%2===0)q+=p;for(let j=(q-lo)>>1;j<C.length;j+=p)C[j]=1;}
  const is=p=>p>=lo&&p<=hi&&!C[(p-lo)>>1];
  for(const t of T){
   const end=Math.min(max-t.O.at(-1),lo+2*block-2);
   function handle(q){
   if(!t.O.every(o=>is(q+o)))return;
   t.hits++;let extra=-9;
   for(let p=q;p<=q+t.O.at(-1);p+=2)if(is(p))extra++;
   if(extra===0)t.clean++;
   if(extra<t.min){t.min=extra;t.best=q;}
   }
   for(const r of t.R){
    let start=lo+((r-lo%210+210)%210);
    if(start<=7)start+=210;
    for(let q=start;q<=end;q+=210)handle(q);
   }
   if(lo===3)for(const q of [3,5,7])if(q<=end)handle(q);
  }
 }
 return T;
}

const check=run(1000000000);
if(check.map(t=>t.hits).join()!=="4,7,13,13"||check.some(t=>t.clean)||check.map(t=>t.min).join()!=="12,17,14,14")throw Error("prime replay");
```

## Keep as much of the actual prime witness as possible

The known witness in increasing half-gap units is (1,2,3,4,5,6,10,17). Among wheel-admissible tapes with one literal tie, at least **five gaps must change**, and the exact shortest tape with just five changes has span **542**, uniquely up to reflecting the original and repaired tape together. It is

```
(1,2,3,7,15,32,72,139) in half-gap units,
(0,2,6,12,26,56,120,264,542) in prime endpoint offsets.
```

The tie is (2,0), so all three genuine minority reversals remain. Its frozen reference is also the original witness's normalized reference, namely outer row-four negatives and the row-six negative at column 1. Thus the same 542 minimum applies if the reference may not be changed. Allowed starting residues modulo 3,5,7 are respectively 2,2,3; together with oddness this is 17 mod 210 for the increasing orientation. This is an admissible repair, not a consecutive-prime occurrence.

**Why at most three old gaps can remain.** If the sole tie is in comparison row one, monotonicity forces its first comparison to be the tie. The starting half-gaps are equal, and the minimal remaining sequence comes from strict inverse summation: (1,1,2,5,11,21,36,57). From index three onward it already exceeds the old tape. If the sole tie is in row two it too must be at column zero, and the componentwise floor is (1,2,3,5,9,16,27,43). Only the first three gaps can survive. In any other row all three starting entries x,y,l are positive, and row three can contain at most one zero. Putting that zero as early as possible gives the componentwise floor (1,2,4,7,12,20,32,49), so at most the first two gaps can survive. These are elementary lower bounds before any wheel. To audit the wheel minimum with three gaps retained, in the first replay replace `if(zz.length===1)` by `if(zz.length===1 && zz[0]==="2:0" && x===1 && y===1)`, and replace the final assertions by `if(by["2:0"]?.[0]!==542 || by["2:0"]?.[1].length!==1) throw Error("five-edit frontier");`. The original cutoff 602 is sufficient.

If no old gaps need be retained but the *frozen reference* is held fixed, the sharp one-total-tie span is **462**, with two normalized tapes. Besides the row-four minority tie in the main table, the equal-span majority-tie tape has increasing prime-unit gaps (2,6,12,22,36,60,116,208), with the sole tie at (3,1), and retains all three live minority reversals. This is why one must distinguish changing the reference, changing the true comparisons, and changing the physical gaps.

## Further finite prime checks

The same segmented replay, with its input gap arrays replaced by (2,4,6,14,30,64,144,278) and (6,6,6,8,12,22,50,100), checks the span-542 five-edit repair and the span-210 five-tie optimum. Through 10⁹ their endpoint hits, with reflections quoted separately, are 4 and 0, then 20 and 16; none is consecutive. The best span-210 reflection starts at **60,437,659**, uses marked offsets (0,100,150,172,184,192,198,204,210), and has precisely three extra primes, at offsets **18,60,132**. Trial division checks that one near occurrence independently. The best increasing span-542 tape still has 21 extra primes. These are no-go results for the fixed templates only.

The independent [exact divisor-cap audit](https://github.com/eliottcassidy2000/math/blob/b5c9d38cb993b2f7284f7170bc6d5e7c14838927/research/gilbreath-exact-crt-caps-for-446-462-one-tie-tapes.md) proves caps 149 and 151 for the 446 and 462 tapes. Those congruences cover unwanted interior offsets without obstructing the desired endpoint forms, but still do not produce a run of consecutive primes.
