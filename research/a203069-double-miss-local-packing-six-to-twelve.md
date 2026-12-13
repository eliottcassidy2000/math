# Extending A203069 local cluster packing to twelve centers

The [earlier packing calculation](https://github.com/eliottcassidy2000/abstract-structures/blob/2188722b2ce4e6154dc7e66b0eeece5998236826/matrix-tournament/a203069-double-miss-cluster-packing.md) gives the exact local diameters for two through five double-miss centers and explains the collar test. Here are all minimizers for six through twelve. Shapes are normalized in units of 210; diameters are in integer units.

| Number of centers | Minimum diameter | All normalized minimizers |
|---:|---:|---|
| 6 | 32,340 | 0,31,44,50,83,154 |
| 7 | 64,050 | 0,19,112,253,255,286,305 |
| 8 | 77,910 | 0,46,85,195,288,319,338,371 |
| 9 | 139,230 | 0,102,115,247,286,421,473,577,663 |
| 10 | 154,140 | 0,19,52,123,429,437,442,682,715,734 |
| 11 | 188,790 | 0,33,52,85,156,462,470,475,715,767,899 / 0,33,52,85,156,470,475,715,748,767,899 / 0,33,184,299,418,475,715,728,748,767,899 |
| 12 | 212,940 | 0,33,52,85,156,462,470,475,715,767,899,1014 |

The six-center optimum extends the unique five-center optimum by one point. This nesting breaks at seven: its unique optimal shape does not contain even a translated copy of the six-center optimum (the latter has span 154 in normalized units; no two points of the seven-center optimizer are that far apart). The same is true after reflection.

## Exactly what the computation decides

The forbidden residues modulo q are the negatives of the union of the core offsets B+210k over centers k. All centers have p=47 mod 210, so the four primes through 7 already pass. A prime q>11m cannot make all residues forbidden for m centers. In particular the replay below checks *every* relevant prime and records all shapes at the optimal cap. For any actual cluster with first center >47, the smallest possible core site is 227>132, so no relevant q can equal a required prime. The exceptional first center 47 is isolated on these scales by the earlier exhaustive search for the second. Consequently the diameters above are unconditional lower bounds on actual clusters.

Conversely each surviving shape admits a fixed progression forcing all collars composite: assign one distinct prime larger than every offset difference and 11m to each collar, then use CRT to impose the corresponding divisibilities and any surviving residue at each small prime. Collars do not coincide with core offsets or with one another. Enlarging p ensures all the imposed divisors are proper. The prime-tuples conjecture on that progression would realize the diameters infinitely often. Local admissibility is not an actual cluster.

## Replay

The test below enumerates only up to the displayed cap for each row, enough since each cap has a witness. A monotone branch cut discards an initial segment whenever its forbidden residues already cover a prime. Once a shorter shape is found the cap shrinks; no feasible minimizer can be dropped by that shrink.

```js
const B=[-30,-28,-24,-18,-16,-10,-6,-4,0,6,12];
const expected=[[6,154,[[0,31,44,50,83,154]]],[7,305,[[0,19,112,253,255,286,305]]],[8,371,[[0,46,85,195,288,319,338,371]]],[9,663,[[0,102,115,247,286,421,473,577,663]]],[10,734,[[0,19,52,123,429,437,442,682,715,734]]],[11,899,[[0,33,52,85,156,462,470,475,715,767,899],[0,33,52,85,156,470,475,715,748,767,899],[0,33,184,299,418,475,715,728,748,767,899]]],[12,1014,[[0,33,52,85,156,462,470,475,715,767,899,1014]]]];
const primes=[];
for(let q=2;q<=132;q++) if(primes.every(p=>q%p)) primes.push(q);
function search(m,cap){
 const P=primes.filter(q=>q>=11&&q<=11*m);
 const full=P.map(q=>(1n<<BigInt(q))-1n);
 const mask=P.map(q=>Array.from({length:q},(_,k)=>B.reduce(
   (a,b)=>a | (1n<<BigInt(((b+210*k)%q+q)%q)),0n)));
 let best=cap, out=[];
 function visit(path,state){
   const k0=path.at(-1);
   if(path.length===m){
     if(k0<best){best=k0;out=[];}
     out.push(path);
     return;
   }
   for(let k=k0+1;k<=best-(m-1-path.length);k++){
     const next=[];
     for(let i=0;i<P.length;i++){
       const x=state[i]|mask[i][k%P[i]];
       if(x===full[i])break;
       next.push(x);
     }
     if(next.length===P.length) visit([...path,k],next);
   }
 }
 visit([0],mask.map(bank=>bank[0]));
 return [m,best,out];
}
for(const row of expected){
 if(JSON.stringify(search(row[0],row[1]))!==JSON.stringify(row))
   throw Error("packing replay failed for "+row[0]);
}
const seven=expected[1][2][0], sixSpan=expected[0][1];
if(seven.some(a=>seven.includes(a+sixSpan))) throw Error("unexpected nesting");
console.log(expected);
```
