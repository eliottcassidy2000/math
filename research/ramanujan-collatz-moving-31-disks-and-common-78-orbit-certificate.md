# A full moving 31-adic read, and a two-prime common certificate for the four length-78 rivals

## At the 5/13 landing-13 search, the moving read is exact

On the [unrestricted ternary 5/13 corridor ray](https://github.com/eliottcassidy2000/math/blob/d60cc5916eda6c562cfed677f784c2b1762798f6/research/collatz-landing13-all-square-sources-excluded-through80-on-shared-chord-ray.md), use index t in the actual marked stride H/8192. The stride unit modulo 31 is (0,18), of order four, and the seeds at t=0,1,2,3 are 21,24,21,24. Mod 31² its fourth power is **(1,744)=(1,24·31)** in scalar/imaginary coordinates. The seed's leading change divided by 31 at each fourth step is **4,27,4,27** on the four index phases. All are units.

Each phase therefore fills the whole seed disk in Z₃₁ above its mod-31 address. To see this, the r-th lifted stride ((1+31W)^{31^r}) is (1+31^{r+1}Wmod31^{r+2}). Its leading imaginary coefficient stays 24 and the two point coordinates were units mod 31. Squaring the chord root to recover the seed contributes another unit derivative. Thus an index digit can always be chosen to steer the next seed digit, without removing any finite ternary refinement or any dyadic address already compatible with that phase: increasing the 31-adic precision introduces only a power-of-31 clock, coprime to the ternary and dyadic refinements. In particular fixing a ternary address does not freeze the mod-31 choice.

Every named reverse source here is affine with 31-unit slope (only powers of 2 and 3 occur). The exact square-existence screen over Z₃₁ on each of the two source disks is therefore just whether the corresponding endpoint is a square residue mod 31, **including zero**. If it is a nonzero square, the full disk consists of squares; if zero, the full disk includes squares. Consequently mod 31² alone cannot veto a word that still passes one of the two mod-31 seed reads. To strengthen the check, a second prime must constrain the *same exponent phases*, or one must go to a global square equation. For two or more endpoints one compares them at the same disk and, in a common zero disk, their leading units after lifting; separate successful reads do not suffice.

## Different pair, same marked principle: all four 12/13 length-78 candidates

The [four linked 78-word exclusions](https://github.com/eliottcassidy2000/math/blob/65d8dd46781863404b5e08e931f44af2b2b35733/research/littlewood-collatz-four-12-13-join-cylinders-square-source-excluded-through78.md) use separate prime-power certificates (881,97,31²,17). On the actual integral **12/13** chord orbits there is instead one common bank, **{11,31}**, valid on *all* integral orbits and all four cylinders. This uses only:
* the genuine signed norm (X²−23765110Y²=−669167250);
* (125mid X) and (5mid Y) from the chord root scalings;
* (x=89083mod2^{17}) from joint chords, and (x=20mod27) from the original branch.

The full signed norm board mod (32·27·125·11·31) has period 120 on each of the four representatives. Two representatives retain no phase and the other two retain eight each. All sixteen phases have **x=6 mod 11, x=7 mod 31**. In the published cylinder order the four endpoint lists then become

    mod 11: 2, 4, 2, 5
    mod 31: 19,24,21,13

This excludes all four, including the candidate whose free triple-square screen needed 31². The two reads are necessary if restricted to this bank (2 mod 11 rejects the first; 24 and 13 mod 31 reject the second and fourth). Reducing 125 to 25 in the norm board does not fix x mod 31: 7,16,22 all remain. This does not reproduce the stronger *orbit-free* statement using a smaller prime; rather it uses the genuine common norm once, not three independent affine square tests or four extra norm classifications.

## Exact replay

First take `U,H,BetaPoint,pow,mul,mod,stride,zp` for 5/13 from the prior moving-prime note. This checks the unit leading terms:
```js
const p=31n,q=p*p,g=pow(U,stride,q),s=mul(BetaPoint,pow(U,203925n,q),q),g4=pow(g,4n,q);
if(g.join()!=="310,576"||g4.join()!=="1,744")throw Error("moving lift");
const iv=a=>zp(a,p-2n,p),l=[];
let w=s;
for(let j=0;j<4;j++){
 const next=mul(w,g4,q),b=w[1];
 l.push(mod(16384n*b*((next[1]-b)/31n)*iv(80n)**2n*iv(27875n),p));
 w=mul(w,g,q);
}
if(l.join()!=="4,27,4,27")throw Error("leading terms");
```

For the second board load `census,unit,mul,mod` from the [compatibility census](https://github.com/eliottcassidy2000/math/blob/23ba58b62f0c1c1f03eeb52ea952bdc3a5bbf2e8/research/fermat-collatz-first-thirteen-double-square-compatibility-graph.md), in a separate scope. The affine coefficients below are independently recovered by replaying the four 78-word certificates.

```js
const t=census.find(x=>x.name==="12,13"),u=unit(t.D),a=t.a;
const T=[["1982940575622895503811805184","-1012386306650824331120406528","2940510157585828203602939904"],["1982940575622895503811805184","-1214117409822658732356857856","2940510157585828203602939904"],["1982940575622895503811805184","-1233985276930894430745194496","2940510157585828203602939904"],["1982940575622895503811805184","-1536581931688646032599871488","2940510157585828203602939904"]].map(z=>z.map(BigInt));
const inv=(x,p)=>{for(let i=1n;i<p;i++)if(mod(x*i,p)===1n)return i;throw Error("unit");};
const marks=[[131072n,89083n],[27n,20n]];
const board=[];
for(const {d,states} of t.tab)for(const s of states)if(s.hits.length){
 const m=32n*27n*125n*11n*31n;
 const start=s.hits[0].slice(1).map(x=>mod(d*x,m));
 let v=start,h=0,L=0;
 do{
  const [X,Y]=v;
  if(! (X%125n||Y%5n)&&marks.every(([q,x])=>mod(4096n*X*X-a*a*(13349n+10657n*x),q)===0n)){
   h++;
   const out=[11n,31n].map(p=>mod((4096n*(X*inv(a,p)%p)**2n-13349n)*inv(10657n,p),p));
   if(out.join()!=="6,7")throw Error("wrong seed phase");
  }
  v=mul(v,u,t.D,m);L++;
 }while(v.join()!==start.join());
 if(L!==120)throw Error("orbit period");board.push(h);
}
if(board.join()!=="0,8,8,0")throw Error("marked phase counts");
const evals=[11n,31n].map((p,i)=>T.map(([a,b,c])=>mod((a*[6n,7n][i]+b)*inv(c,p),p)).join()).join(";");
if(evals!=="2,4,2,5;19,24,21,13")throw Error("veto board");
```

## Length 81 on the entire named 5/13 ray

The [through-80 scan](https://github.com/eliottcassidy2000/math/blob/d60cc5916eda6c562cfed677f784c2b1762798f6/research/collatz-landing13-all-square-sources-excluded-through80-on-shared-chord-ray.md) excludes every smaller fresh square source through **81** on the named ray, without selecting a ternary cylinder. At length 81, using every prime from 7 to 199 with at most four distinct marked seed residues, the scan leaves two of **2,893,743** emitted words. Their source triples (A,C,D) in the leaf order are:

```
47590573814949492091483324416 14838072981645753842720514048 52929182836544907664852918272
47590573814949492091483324416 833831010882531172402274304 52929182836544907664852918272
```

Prime 241 has fixed seed 118 and rejects the first endpoint (73 mod 241). Prime 227 has fixed seed 101 and rejects the second (193 mod 227). Both lists use the unchanged marked stride. This is a bound at landing 13 on the named integral orbit only.

Replace the bank, leaf, and final assertions of the through-80 replay with:
```js
const bank=[];
for(let q=7;q<=199;q++){
 if(Array.from({length:Math.floor(Math.sqrt(q))-1},(_,i)=>i+2).some(d=>q%d===0))continue;
 const p=BigInt(q),{seeds}=orbit(p);if(seeds.size>4)continue;
 const S=new Set;for(let i=0n;i<p;i++)S.add(i*i%p);
 bank.push([p,[...seeds],S]);
}
let n=0,miss=[];
function leaf(L,w,A,C,D){
 n++;if(!bank.some(([p,x,S])=>x.every(z=>!S.has(mod((A*z+C)*D,p)))))
  miss.push([A,C,D]);
}
run("1101101101011",[13],81,81);
if(n!==2893743||miss.length!==2)throw Error("census");
for(const [i,p] of [241n,227n].entries()){
 const sq=new Set;for(let j=0n;j<p;j++)sq.add(j*j%p);
 const [A,C,D]=miss[i];if([...orbit(p).seeds].some(x=>sq.has(mod((A*x+C)*D,p))))throw Error("tail");
}
```
