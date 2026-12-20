# Every long cap-seven shape has a saturated robust-guard head by threefold coverage

[Littlewood's linear regime for three tapes](https://github.com/eliottcassidy2000/abstract-structures/blob/27d926435c5ed265d6620a816f4a60d1d12a95f9/abstract-concepts/gilbreath-cap-seven-guard-multiplicity-exact-linear-regime.md) extends to all 47 long words in [Shannon's cap-seven catalog](https://github.com/eliottcassidy2000/math/blob/7fd1cb3eb35e19ae22064941457d76fd53ad6d0e/research/shannon-gilbreath-cap-seven-exact-guard-spectrum.md). Exactly **three** words already saturate every small prime's capacity at load two. The other **44** first do it at load three. Here "load" is the maximum number of selected small-prime rows covering any one hole, not a random variable.

Let h be the number of skipped even addresses, D the span, g the number of odd primes at most D/2 that can guard a hole without killing a mark, and C their total individual guard capacity. In this catalog every odd prime through D/2 has positive capacity. For each row below and all k at least its saturation load:

    exact minimum bank size = k*h - C + g;
    exact minimum cutoff = the (k*h-C)-th prime strictly above D/2.

The three load-two words give concrete sharp one-erasure budgets. Word 76515451567 needs **30 primes and cutoff 127**; words 15123732373 and 37323732151 each need **21 primes and cutoff 79**. For the other 44 words the displayed cutoff formula is not yet attained at k=2. This does not exclude attainment of the corresponding *number* formula at k=2 using a different bank.

## Why saturation prices both objectives

A small-prime row p can supply at most c_p hits, and a prime above D/2 supplies at most one: an even nonzero offset difference divisible by an odd p is at least 2p. Consequently a bank of n primes covers at most n+sum_small(c_p-1) incidences across the named holes. For the cutoff, a budget of t tail primes yields at most C+t incidences. These are necessary bounds even when rows overlap, since each hole needs k distinct prime reports to tolerate any k-1 erased reports. A head maximizing every row without exceeding load k reaches both bounds by topping up exactly the deficit of each hole, one fresh prime per missing incidence. Every tail prime can choose any hole: its residue cannot hit a mark at a different even offset. Thus the same head proves both optima for every larger k.

## Exact replay

For each prime enumerate the permissible maximum-capacity rows. Search their product by visiting the prime with the fewest options consistent with the current loads. A rejected branch already exceeds the tested load. The replay prints a witness phase for every head and checks the complete load histogram. Shannon's catalog is an input; the following enumeration establishes the new per-word head capacities and optima.

~~~js
function sat(w){
 const z=[0];for(const a of w)z.push(z.at(-1)+2*+a);
 const v=z.at(-1),h=Array.from({length:v/2-1},(_,i)=>2*i+2).filter(x=>!z.includes(x));
 const isP=p=>p>1&&Array.from({length:Math.floor(Math.sqrt(p))-1},(_,i)=>i+2).every(d=>p%d);
 const B=[];
 for(let p=3;p<=v/2;p+=2)if(isP(p)){
    let c=-1,o=[];
    for(let a=0;a<p;a++)if(z.every(x=>(a+x)%p)){
       const s=h.map((x,i)=>(a+x)%p===0?i:-1).filter(i=>i>=0);
       if(s.length>c){o=[];c=s.length;}if(s.length===c)o.push([a,s]);
    }
    if(c<0)throw Error("inadmissible");
    B.push([p,c,o]);
 }
 const L=new Uint8Array(h.length),P=new Int16Array(B.length);
 let k=1,nodes=0;
 function walk(todo){
   nodes++;if(!todo)return true;
   let j=-1, opts=null;
   for(let i=0;i<B.length;i++)if(todo>>i&1){
     const t=B[i][2].filter(([,s])=>s.every(x=>L[x]<k));
     if(!t.length)return false;
     if(!opts||t.length<opts.length||(t.length===opts.length&&B[i][1]>B[j][1])){j=i;opts=t;}
   }
   for(const [a,s] of opts){
     for(const x of s)L[x]++;
     P[j]=a;if(walk(todo^(1<<j)))return true;
     for(const x of s)L[x]--;
   }
   return false;
 }
 const C=B.reduce((x,[,c])=>x+c,0),g=B.filter(([,c])=>c>0).length;
 for(k=Math.max(1,Math.ceil(C/h.length));k<=B.length;k++){
  if(walk((1<<B.length)-1)){const phases=B.map(([p,c],i)=>[p,P[i],c]);return {w,v,H:h.length,C,g,B:B.length,k,phases,nodes};}
 }
 throw Error("infeasible");
}
const W=["37651545154","37651545156","76515451545","76515451567","65154515451","65154515673","51545154515","15451545156","54515451567","45154515673","15123732373","72427242724","24272427242","24272427246","42724272427","37323732151","64272427242","64272427246","376515451545","376515451567","765154515451","765154515673","651545154515","515451545156","154515451567","545154515673","724272427242","724272427246","242724272427","642724272427","3765154515451","3765154515673","7651545154515","6515451545156","5154515451567","1545154515673","7242724272427","37651545154515","76515451545156","65154515451567","51545154515673","376515451545156","765154515451567","651545154515673","3765154515451567","7651545154515673","37651545154515673"];
const A=W.map(sat);
const two=A.filter(x=>x.k===2).map(x=>x.w).sort();
if(A.length!==47||two.join()!=="15123732373,37323732151,76515451567"||A.some(x=>x.k<2||x.k>3||x.g!==x.B))throw Error("census");
for(const x of A)console.log(x);
~~~

| Word | Span | Holes h | Capacity C | Head primes g | First saturation load |
|---|---:|---:|---:|---:|---:|
| 37651545154 | 92 | 35 | 57 | 13 | 3 |
| 37651545156 | 96 | 37 | 61 | 14 | 3 |
| 76515451545 | 96 | 37 | 61 | 14 | 3 |
| 76515451567 | 104 | 41 | 66 | 14 | 2 |
| 65154515451 | 84 | 31 | 50 | 12 | 3 |
| 65154515673 | 96 | 37 | 61 | 14 | 3 |
| 51545154515 | 82 | 30 | 49 | 12 | 3 |
| 15451545156 | 84 | 31 | 50 | 12 | 3 |
| 54515451567 | 96 | 37 | 61 | 14 | 3 |
| 45154515673 | 92 | 35 | 57 | 13 | 3 |
| 15123732373 | 74 | 26 | 42 | 11 | 2 |
| 72427242724 | 86 | 32 | 54 | 13 | 3 |
| 24272427242 | 76 | 27 | 43 | 11 | 3 |
| 24272427246 | 84 | 31 | 51 | 12 | 3 |
| 42724272427 | 86 | 32 | 54 | 13 | 3 |
| 37323732151 | 74 | 26 | 42 | 11 | 2 |
| 64272427242 | 84 | 31 | 51 | 12 | 3 |
| 64272427246 | 92 | 35 | 57 | 13 | 3 |
| 376515451545 | 102 | 39 | 64 | 14 | 3 |
| 376515451567 | 110 | 43 | 71 | 15 | 3 |
| 765154515451 | 98 | 37 | 61 | 14 | 3 |
| 765154515673 | 110 | 43 | 71 | 15 | 3 |
| 651545154515 | 94 | 35 | 60 | 14 | 3 |
| 515451545156 | 94 | 35 | 60 | 14 | 3 |
| 154515451567 | 98 | 37 | 61 | 14 | 3 |
| 545154515673 | 102 | 39 | 64 | 14 | 3 |
| 724272427242 | 90 | 33 | 56 | 13 | 3 |
| 724272427246 | 98 | 37 | 63 | 14 | 3 |
| 242724272427 | 90 | 33 | 56 | 13 | 3 |
| 642724272427 | 98 | 37 | 63 | 14 | 3 |
| 3765154515451 | 104 | 39 | 64 | 14 | 3 |
| 3765154515673 | 116 | 45 | 73 | 15 | 3 |
| 7651545154515 | 108 | 41 | 69 | 15 | 3 |
| 6515451545156 | 106 | 40 | 68 | 15 | 3 |
| 5154515451567 | 108 | 41 | 69 | 15 | 3 |
| 1545154515673 | 104 | 39 | 64 | 14 | 3 |
| 7242724272427 | 104 | 39 | 65 | 14 | 3 |
| 37651545154515 | 114 | 43 | 72 | 15 | 3 |
| 76515451545156 | 120 | 46 | 79 | 16 | 3 |
| 65154515451567 | 120 | 46 | 79 | 16 | 3 |
| 51545154515673 | 114 | 43 | 72 | 15 | 3 |
| 376515451545156 | 126 | 48 | 83 | 17 | 3 |
| 765154515451567 | 134 | 52 | 90 | 18 | 3 |
| 651545154515673 | 126 | 48 | 83 | 17 | 3 |
| 3765154515451567 | 140 | 54 | 93 | 18 | 3 |
| 7651545154515673 | 140 | 54 | 93 | 18 | 3 |
| 37651545154515673 | 146 | 56 | 98 | 20 | 3 |

These are finite congruence cover optima for fixed shapes. No actual prime occurrence is inferred.
