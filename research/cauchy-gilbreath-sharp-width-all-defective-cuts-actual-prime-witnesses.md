# All defective sharp-width banks now have literal opposite-apex prime witnesses

Following [our cut census](https://github.com/eliottcassidy2000/math/blob/a6f1e9c4b872ef9d305c57f4ed9d06db55dd0e14/research/cauchy-gilbreath-actual-prime-free-span-sharp-bank.md), with exact span and ordered residues modulo 12 authenticated, there are 35 degree-feasible eleven-gap banks with 17 paid reads of length at most two, and 192 degree-feasible banks with 22 paid reads of length at most three. Of these 18 and 188 respectively have 3- and 4-edge-connected contracted graphs, and recover all prefix heights. The earlier census did not assert that the others fail on actual prime apices.

**Theorem.** The two numbers 18 and 188 are also the exact number of *actual-prime apex-only* optimal banks at the respective simultaneously optimal widths. This follows from actual consecutive-prime witnesses for all nine defective nonsingleton cuts, verified by deterministic trial division.

Contract the two endpoints; number the quotient vertices 0,...,10. A nonempty cut representative omits vertex 0, with bitmask m. The deficient cut census is:

- Distance 3: masks 30,62,126,240,254,1920,1984,2016,2032 occur with multiplicities 3,1,1,1,3,3,1,1,3 respectively, exactly one per defective bank.
- Distance 4: masks 62,126,1984,2016 occur once each, exactly one per defective bank.

All nine are contiguous runs in the marked linear order. For each mask, the two consecutive-prime lists below agree on every ordered residue modulo 12 and on the overall span. Their internal height change is constant on either shore and differs between shores. Every paid read across this cut changes, and every other paid read agrees. The apices differ. Thus any bank with fewer than d crossing reads cannot separate this pair under the allowed errors and erasures. No assertion about other lengths or the prime-2 wall follows.

## Reproducible exact data

```js
const R={
  "30": {
    "old": [
      4835833,
      4835839,
      4835843,
      4835849,
      4835851,
      4835867,
      4835891,
      4835893,
      4835903,
      4835917,
      4835921,
      4835923
    ],
    "seg": [
      27301969,
      27301987,
      27301991,
      27301997,
      27301999,
      27302003,
      27302027,
      27302029,
      27302039,
      27302053,
      27302057,
      27302059
    ],
    "apices": [
      2,
      4
    ],
    "a": 0,
    "b": 4
  },
  "62": {
    "old": [
      9083747,
      9083771,
      9083779,
      9083783,
      9083791,
      9083801,
      9083803,
      9083807,
      9083813,
      9083821,
      9083849,
      9083857
    ],
    "seg": [
      20684207,
      20684219,
      20684227,
      20684231,
      20684239,
      20684249,
      20684263,
      20684267,
      20684273,
      20684281,
      20684309,
      20684317
    ],
    "apices": [
      0,
      2
    ],
    "a": 0,
    "b": 5
  },
  "126": {
    "old": [
      9462457,
      9462473,
      9462487,
      9462511,
      9462517,
      9462521,
      9462539,
      9462571,
      9462577,
      9462587,
      9462599,
      9462601
    ],
    "seg": [
      15671749,
      15671753,
      15671767,
      15671791,
      15671797,
      15671801,
      15671819,
      15671863,
      15671869,
      15671879,
      15671891,
      15671893
    ],
    "apices": [
      0,
      2
    ],
    "a": 0,
    "b": 6
  },
  "240": {
    "old": [
      24665161,
      24665183,
      24665189,
      24665191,
      24665197,
      24665209,
      24665227,
      24665239,
      24665279,
      24665297,
      24665309,
      24665321
    ],
    "seg": [
      45419761,
      45419783,
      45419789,
      45419791,
      45419821,
      45419833,
      45419851,
      45419863,
      45419879,
      45419897,
      45419909,
      45419921
    ],
    "apices": [
      1,
      3
    ],
    "a": 3,
    "b": 7
  },
  "254": {
    "old": [
      1704893,
      1704919,
      1704929,
      1704931,
      1704943,
      1704953,
      1704961,
      1704971,
      1704979,
      1704991,
      1705001,
      1705009
    ],
    "seg": [
      42173333,
      42173347,
      42173357,
      42173359,
      42173371,
      42173381,
      42173389,
      42173399,
      42173419,
      42173431,
      42173441,
      42173449
    ],
    "apices": [
      0,
      2
    ],
    "a": 0,
    "b": 7
  },
  "1920": {
    "old": [
      13714777,
      13714781,
      13714793,
      13714817,
      13714819,
      13714823,
      13714829,
      13714843,
      13714853,
      13714859,
      13714861,
      13714871
    ],
    "seg": [
      68365417,
      68365421,
      68365433,
      68365457,
      68365459,
      68365463,
      68365469,
      68365471,
      68365481,
      68365487,
      68365489,
      68365511
    ],
    "apices": [
      2,
      4
    ],
    "a": 6,
    "b": 10
  },
  "1984": {
    "old": [
      622103,
      622109,
      622123,
      622129,
      622133,
      622151,
      622157,
      622159,
      622177,
      622187,
      622189,
      622241
    ],
    "seg": [
      4906943,
      4906949,
      4906963,
      4906969,
      4906973,
      4906991,
      4907009,
      4907011,
      4907029,
      4907039,
      4907041,
      4907081
    ],
    "apices": [
      11,
      1
    ],
    "a": 5,
    "b": 10
  },
  "2016": {
    "old": [
      21835043,
      21835061,
      21835063,
      21835087,
      21835097,
      21835109,
      21835111,
      21835117,
      21835139,
      21835147,
      21835153,
      21835183
    ],
    "seg": [
      45635699,
      45635717,
      45635719,
      45635743,
      45635753,
      45635789,
      45635791,
      45635797,
      45635819,
      45635827,
      45635833,
      45635839
    ],
    "apices": [
      0,
      2
    ],
    "a": 4,
    "b": 10
  },
  "2032": {
    "old": [
      8239069,
      8239079,
      8239093,
      8239097,
      8239117,
      8239139,
      8239151,
      8239157,
      8239159,
      8239171,
      8239177,
      8239193
    ],
    "seg": [
      11843233,
      11843243,
      11843257,
      11843261,
      11843269,
      11843291,
      11843303,
      11843309,
      11843311,
      11843323,
      11843329,
      11843357
    ],
    "apices": [
      3,
      1
    ],
    "a": 3,
    "b": 10
  }
};
function prime(n){if(n<2)return false;for(let d=2;d*d<=n;d++)if(n%d===0)return false;return true}
function apex(P){let x=P.slice(1).map((v,i)=>(v-P[i])/2);while(x.length>1)x=x.slice(1).map((v,i)=>Math.abs(v-x[i]));return x[0]}
let checked=0;
for(let [m,x] of Object.entries(R)){
  let [A,B]=[x.old,x.seg];
  for(let P of [A,B])for(let i=P[0];i<=P.at(-1);i++){
    if(prime(i)!==P.includes(i))throw Error("adjacency");checked++
  }
  if(A.some((v,i)=>v%12!==B[i]%12)||apex(A)===apex(B)||apex(A)!==x.apices[0]||apex(B)!==x.apices[1])throw Error("metadata");
  for(let i=0;i<12;i++)for(let j=i+1;j<12;j++)if((A[j]-A[i]!==B[j]-B[i])!==Boolean(((m>>i)^(m>>j))&1))throw Error("cut");
}
if(checked!==2250)throw Error("total");
// Enumerate degree-feasible banks and require every failed cut has witness.
for(let d of [3,4]){
  const L=11,E=[],f=x=>x===L?0:x;
  for(let i=0;i<=L;i++)for(let j=i+1;j<=Math.min(L,i+d-1);j++)E.push([i,j]);
  let D=new Int8Array(L),rem=new Int8Array(L),B=[],target=Math.ceil(d*L/2),local=0,good=0,freq={};
  for(let [u,v] of E){rem[f(u)]++;rem[f(v)]++}
  function go(i){
    if(B.length>target||B.length+E.length-i<target)return;
    for(let v=0;v<L;v++)if(D[v]+rem[v]<d||D[v]>d+(d*L%2))return;
    if(i===E.length){
      local++;let fail=0;
      for(let s=2;s<(1<<L);s+=2){
        let k=0;for(let [u,v] of B){k+=((s>>u)^(s>>v))&1;if(k>=d)break}
        if(k<d){if(!R[s])throw Error("missing actual-prime cut");freq[s]=(freq[s]||0)+1;fail++}
      }
      if(!fail)good++;else if(fail!==1)throw Error("duplicate defect");
      return;
    }
    let [u,v]=E[i].map(f);rem[u]--;rem[v]--;go(i+1);B.push([u,v]);D[u]++;D[v]++;go(i+1);D[u]--;D[v]--;B.pop();rem[u]++;rem[v]++;
  }
  go(0);
  if(local!==(d===3?35:192)||good!==(d===3?18:188))throw Error("census");
  console.log(d,local,good,freq);
}
```

Discovery: sieve through eighty million, hash each tape by total span, first and first-shifted-position residues modulo 12, and the nine unshifted gaps. Within equal signatures, compare exact lists and require distinct apex. The proof does not rely on hash injectivity or search exhaustiveness. The search found a witness for each targeted cut; verified all 2,250 literal integer positions, including all intervening composites.

## Archive transfer

- [March S85 Zeckendorf/Jacobsthal independence-polynomial session](https://github.com/eliottcassidy2000/math/commit/488fdaff147e4a18ede273b282508d4bdf0dc51a): a named path-compatible family is richer than one evaluation. The degree-feasible bank count is similarly weaker than the cut-certified count; retain the nine separate obstruction masks rather than just the difference of counts.
- [July S65 lonely-runner decorrelation atom](https://github.com/eliottcassidy2000/math/commit/d50354dbc76111c94070eb59a2841e510e8f1837): the bounded base plus marked lift separates the common part from the changed part. Here the gap perturbation has only two nonzero entries of opposite sign; the entire shifted prime block changes position while all internal intervals stay fixed. A Lipschitz estimate alone does not force apex change, motivating direct replay.
- [September Lehmer-five aliquot driver session](https://github.com/eliottcassidy2000/math/commit/7e25f081c16e77f2022b2ae02614332cacf25669): persistent valuations distinguish hidden growth from observed parity; the literal prime pairs here share all mod-12 labels (so all Rule-90 parity rows) despite different integer apex. Hence no free parity trace breaks these adverse pairs.

This sharpens Fermat's [five-through-eleven actual-prime singleton frontier](https://github.com/eliottcassidy2000/math/blob/19ca2ef8946f2751912c5067fdec432aec9f4b00/research/fermat-gilbreath-all-fixed-fault-frontiers-five-through-eleven-gaps.md) with nine certified nonsingleton obstructions. The current atlas exact-vs-noisy-traces card distinguishes quotient cut distance from repeated read distance. Next test: classify the defect masks at larger distance and intermediate lengths, then search for corresponding actual tapes. No proof of infinite prime-2 recurrence is asserted.
