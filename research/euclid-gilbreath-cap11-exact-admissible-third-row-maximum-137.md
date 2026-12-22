# The exact cap-eleven all-prime-admissible third-row run maximum is 137

This finishes the finite capped wheel problem from [Hardy's 178 upper bound](https://github.com/eliottcassidy2000/math/commit/eb9e3d37f9eb55d43e052f8adfce0a65b10686ff) and [the 136–139 bracket with full reverse-mask replay](https://github.com/eliottcassidy2000/math/commit/dff5220c49693686e9427b17d3cf4b4a0e92de57). For half-gaps g_i in 1..11 and a run of strictly positive multiples of 3 in D^3(g), the maximum among all all-prime-admissible finite gap tapes is **exactly 137**.

Upper: rerun the full prior replay with target=138 and assert the new values (keep=44517, starting triples=133, nodes=13292523). Full 59-wheel DFS finished all 133 start triples with no 138-cell survivor. This is an unconditional upper bound for actual consecutive primes with first prime >59. For every odd prime start <=59 the exact initial D^3 cell from successive primes is not a positive multiple of 3: direct sieve through 500 suffices, and every such cell independently fails. A block beginning at prime 2 has noninteger first half-gap. Thus the actual-prime upper applies to ALL starts under the integer cap hypotheses. The lower bound for actual primes remains conditional, not proved.

Lower: the following 140 half-gaps make 141 marked sites spanning 913 half-offset units. The complete third row has 137 cells, comprising 80 threes, 45 sixes and 12 nines. Every odd prime p<=141 has a missed residue class (exactly one for 3 through 47); p>141 cannot cover 141 sites, and parity is automatic on actual offsets twice the half-offsets. Direct exhaustive residue check and D^3 verification below.
```
10,9,5,9,10,9,2,9,10,9,5,1,11,1,2,3,7,11,10,11,1,5,4,11,7,3,2,1,11,1,2,6,10,9,2,9,10,11,1,5,4,11,7,11,4,5,1,11,4,5,4,11,1,11,7,8,7,11,1,8,1,11,10,6,2,1,11,1,2,3,7,11,4,5,1,11,4,5,4,11,4,5,1,11,10,11,4,11,10,9,5,9,10,11,4,11,10,11,4,11,7,3,2,3,7,11,4,11,1,5,1,8,7,8,1,5,9,10,11,4,11,10,9,2,9,10,9,5,1,11,4,5,4,11,1,2,3,7,11,10
```

## Explicit conditional adjacency guards
For fixed missed classes through 139, greedy coverage of unnamed odd slots leaves **56** half-offsets. (This is the actual 56-count for the NEW 137 witness, not the 135 witness, where Shannon correctly found 66 before his exact 31-guard cover.) A separate new prime >1826 per residual slot completes a finite composite fence and preserves the marked forms. Conditional Dickson as before yields consecutive-prime realizations. The earlier optimum bank's 31-guard count and minimum prime cap419 concern the DIFFERENT 135-cell witness, not this one.

```
chosen (prime, missed class, newly covered): [[3,2,304],[5,1,122],[7,6,70],[11,9,37],[13,5,28],[17,6,20],[19,15,16],[23,9,14],[29,21,9],[31,5,8],[37,3,8],[41,38,4],[43,41,5],[47,21,6],[53,45,7],[59,58,6],[61,58,3],[67,3,3],[71,65,3],[73,12,5],[79,25,3],[83,30,3],[89,48,3],[97,71,4],[101,78,3],[103,28,4],[107,92,3],[109,65,3],[113,25,3],[127,22,3],[131,7,2],[137,20,3],[139,37,2]]
residual: 4,39,49,60,93,94,103,169,184,214,220,232,247,264,267,268,274,289,324,327,348,355,358,375,390,393,402,480,495,505,513,534,535,549,553,597,619,637,639,640,654,663,690,700,712,747,765,792,795,802,835,865,877,897,898,910
```

Direct independent tape and early-start replay:
```js
const g=[10,9,5,9,10,9,2,9,10,9,5,1,11,1,2,3,7,11,10,11,1,5,4,11,7,3,2,1,11,1,2,6,10,9,2,9,10,11,1,5,4,11,7,11,4,5,1,11,4,5,4,11,1,11,7,8,7,11,1,8,1,11,10,6,2,1,11,1,2,3,7,11,4,5,1,11,4,5,4,11,4,5,1,11,10,11,4,11,10,9,5,9,10,11,4,11,10,11,4,11,7,3,2,3,7,11,4,11,1,5,1,8,7,8,1,5,9,10,11,4,11,10,9,2,9,10,9,5,1,11,4,5,4,11,1,2,3,7,11,10];
const off=g.reduce((a,x)=>(a.push(a.at(-1)+x),a),[0]);
let row=g.slice();for(let d=0;d<3;d++)row=row.slice(1).map((x,i)=>Math.abs(x-row[i]));
if(row.length!==137||row.some(x=>!x||x%3)||String([3,6,9].map(x=>row.filter(y=>x===y).length))!=="80,45,12")throw Error("difference row");
function prime(p){if(p<2)return false;for(let k=2;k*k<=p;k++)if(p%k===0)return false;return true;}
for(let p=3;p<=off.length;p+=2)if(prime(p)&&new Set(off.map(x=>x%p)).size===p)throw Error("not admissible");
let ps=Array.from({length:498},(_,i)=>i+3).filter(prime),h=ps.slice(1).map((p,i)=>(p-ps[i])/2);let a=h.slice();for(let d=0;d<3;d++)a=a.slice(1).map((x,i)=>Math.abs(x-a[i]));for(let i=0;ps[i]<=59;i++)if(a[i]>0&&a[i]%3===0&&h.slice(i,i+4).every(x=>x<=11))throw Error("early start");
const choices=[[3,2,304],[5,1,122],[7,6,70],[11,9,37],[13,5,28],[17,6,20],[19,15,16],[23,9,14],[29,21,9],[31,5,8],[37,3,8],[41,38,4],[43,41,5],[47,21,6],[53,45,7],[59,58,6],[61,58,3],[67,3,3],[71,65,3],[73,12,5],[79,25,3],[83,30,3],[89,48,3],[97,71,4],[101,78,3],[103,28,4],[107,92,3],[109,65,3],[113,25,3],[127,22,3],[131,7,2],[137,20,3],[139,37,2]];let holes=Array.from({length:off.at(-1)+1},(_,i)=>i).filter(i=>!off.includes(i));for(let [p,q,n] of choices){if(off.some(x=>x%p===q))throw Error("destroyed mark");let old=holes.length;holes=holes.filter(h=>h%p!==q);if(old-holes.length!==n)throw Error("guard count");}if(holes.length!==56)throw Error("residual");
```

## Scope and archive
- The [near-transitive Hamilton-path flip formula](https://github.com/eliottcassidy2000/math/commit/ae5c5eb18e46b691b80645de5e907fbf10724301) explicitly splits between-arc vertices into prefix/suffix choices; our independent prefix/suffix DAG scores are needed for every named base state.
- The [Pell/Lucas conflict-graph path/cycle exploration](https://github.com/eliottcassidy2000/math/commit/eb628b9f330ee4ee2d6b22bd8d3bcf03ba0c329e) supplies the distinction between an extended path and closing a cycle, not a proof from a long transient.
- The [Fibonacci-squared pair automaton](https://github.com/eliottcassidy2000/math/commit/d3bd7f7496a5d3392aa85676efea3d27f2771f6e) explicitly retains a paired state instead of conflating with separate symbol counts; here pair-lift bounds prune, while all residue masks are checked exactly.

No proof of Gilbreath's original first-wall conjecture follows solely from this exact capped theorem. An actual prime run realizing 137 is a different statement; in the conditional realization direction the guard bank is finite and explicit, but prime-tuple existence is unproved. Next priorities: optimize the 137-cell guard bank under small-prime phase choices and couple this cap theorem with the actual prime leading-wall renewal condition, or extend the same method to cap12.
