# Exact extremal palettes give a depth-four cap-three prime barrier

[Hadamard's dyadic ancestry](https://github.com/eliottcassidy2000/math/blob/65e3c23cef3106d586916006c0933a63a802e39f/research/hadamard-gilbreath-dyadic-ancestry-and-cap-three-wall.md) rules out an even maximum when a divisibility mark changes. For the *exact* maximum the whole input palette is actually forced, including for odd maxima. Combining that stronger restriction with consecutive-prime residues improves the first possible crossing bound in a cap-three cone.

## Exact top-of-range rule

Fix H>0 and a cone with t+1 entries in [0,H]. Its depth-t absolute-difference apex equals H if and only if the entries all belong to {0,H} and the XOR of their H-indicators at indices a with a & t = a equals one. This generalizes the cap-two seed restriction used in the [four-million handoff](https://github.com/eliottcassidy2000/math/blob/af5883368905d7d43530cb9224b5b6d4546f53dc/research/gilbreath_four_million_cap_four_handoff_and_sharp_five_reads_20261215.md) and the [cap-three binary-mask rule](https://github.com/eliottcassidy2000/math/blob/2e906401a071e40b20efa82dc1cf4051a2b96ff0/research/erdos-gilbreath-cap-three-alternating-run-cooling.md). For necessity on the palette, induct on t: the preceding difference row must have only 0 and H, including at least one H. An adjacent original pair at difference H is necessarily (0,H) or (H,0); moving out along the whole row, differences 0 or H can only maintain those two permitted values. The converse and the remaining condition are Rule 90 modulo two on the scaled binary tape. This also applies to an initial interval [A,B], t≥1, with endpoint heights A,B and exact upper range B−A, by subtracting A.

Thus for a cone on actual odd-prime half-gaps under an integer cap G, any depth-t apex equal to G−1 needs *every* half-gap equal to 1 or G, and must read odd parity of the locations of the 1s (or equivalently of the Gs) on the Pascal row. Merely divisibility of the base is weaker. In the anchored triangle, the first three half-gaps are 1,1,2, so whenever t≥2 and the given prefix cap is G≥3, that leading half-gap read is at most G−2. This is a saving of one more unit over the basic range bound, not a uniform bound on the prime gaps themselves.

## A wheel with an exact named outlier position

Consider a block whose first prime exceeds 3. All marked primes avoid residue zero mod 3.

- If G≡1 mod 3, the two permitted gaps move in the same nonzero direction. Two such gaps are already impossible.
- If G≡2 mod 3, the gaps must alternate. Its binary indicator is constant after the first difference and zero after the second. Hence a depth ≥2 apex cannot attain G−1.
- If G≡0 mod 3, the G gaps leave the residue unchanged, and at most one gap of 1 can occur. A positive apex requires exactly one such gap, at an index a selected by the Pascal parity row.

In this last case use any odd p not dividing G, with the whole prime block above p. Normalize residues by the nonzero step 2G. Put δ=G^(−1) mod p in {1,…,p−1}. If the prime just before the gap of 1 has normalized residue e in {1,…,p−1}, the next has f=e+δ mod p, f nonzero. If there are t+1 raw gaps, then the first a are G and the last t−a are G. Avoidance of zero along the two walks says exactly
```
     max(0,t−(p−1−f)) ≤ a ≤ min(t,e−1).
```
The condition on a is common to the modular and Pascal tests: keep only those a with a & t=a. This is an exact criterion for the {1,G} palette at cap G−1 on the named mod-3 and mod-p wheels (allowing a choice of start residues). Other primes and actual adjacency may impose further restrictions.

**At cap G=3 this proves a sharp all-height depth threshold.** Use p=5, δ=2. Every admissible e,f permits a≤3 and t−a≤3. At t=4 only the two endpoints are in the Pascal mask, both impossible. At t=5 it selects 0,1,4,5 but a must be 2 or 3. At t=6 only a=3 is possible and is not selected. For t>6 no a survives even the wheel. So every actual cone starting above 5, with all raw half-gaps≤3, is binary from depth four on. The consecutive primes 47,53,59,61,67 give half-gaps (3,3,1,3) and a height-two apex at depth three, so the cutoff cannot improve. Starting at 3 or 5 is also safe at depth four and later under this cap: any such cone contains the half-gap 2 between 7 and 11, forbidding the only extremal palette. In the leading column itself, every capped-three finite prefix is safe already (the first two half-gaps equal one and the longer ones contain the 2).

This proves an actual-prime result for a bounded local palette. It does not show that an unrestricted leading cone ever acquires such a cap. The [orange staircase](https://github.com/eliottcassidy2000/math/blob/af5883368905d7d43530cb9224b5b6d4546f53dc/05-knowledge/results/nim39_fraction_dynamics_20261210/GILBREATH-NESTED-STAIRCASES.md) is useful as the set of possible crossings; the visible quantity here is an exact palette plus the position of its sole exception, not cover area. This complements [Euclid's marked sibling toll](https://github.com/eliottcassidy2000/math/blob/61e85a519604ab80c3f09232b8f71b0e83f1d24a/research/euclid-gilbreath-leading-wall-path-tolls-and-critical-orange-cell.md).

The replay below checks the general extremal identity on 1,419,726 cones, the cap-three wheel mask, and the actual sharp witness via a prime sieve.
```js
function verify(){
 const A=new Uint8Array(10000);for(let i=2;i*i<A.length;i++)if(!A[i])for(let j=i*i;j<A.length;j+=i)A[j]=1;
 const P=[];for(let i=3;i<A.length;i+=2)if(!A[i])P.push(i);
 const g=P.slice(1).map((p,i)=>(p-P[i])/2);
 let match=null;
 const apex=w=>{w=w.slice();while(w.length>1)w=w.slice(1).map((x,i)=>Math.abs(x-w[i]));return w[0]};
 for(let i=0;i+4<g.length;i++)if(P[i]>5&&Math.max(...g.slice(i,i+4))<=3&&apex(g.slice(i,i+4))===2){match=[P.slice(i,i+5),g.slice(i,i+4)];break;}
 const W=[];for(let t=1;t<=12;t++){const a0=[];for(let a=0;a<=t;a++)if((a&t)===a&&[1,2,3,4].some(e=>{const f=(e+2)%5;return f&&a<=e-1&&t-a<=4-f;}))a0.push(a);W.push(a0);}
 let n=0;
 for(let H=1;H<=6;H++)for(let t=1;t<=6;t++){
  for(let k=0;k<(H+1)**(t+1);k++){let y=k,w=[];for(let j=0;j<=t;j++){w.push(y%(H+1));y=Math.floor(y/(H+1));}
   const expect=w.every(x=>x===0||x===H)&&w.reduce((v,x,j)=>v^((j&t)===j&&x?1:0),0)===1;
   if((apex(w)===H)!==expect)throw Error(w);n++;}
 }
 return {match,W,n};
}
const r=verify();
if(r.n!==1419726 || r.W.slice(3).some(a=>a.length) || String(r.match?.[0])!=="47,53,59,61,67")throw Error(JSON.stringify(r));
```

**Cap-four leading-column corollary.** If a finite prime prefix from 3 has every half-gap at most 4, its depth-two row is already capped at 2. Any 3 would require a length-three {1,4} cone, impossible mod 3 above prime 3 because the two allowed advances agree and two successive such advances hit zero. The first cone from 3 contains the initial 2, so is not an exception. The leading depth-two cell is 1, from (1,1,2). Thus no subsequent leading cone in this capped-two row can attain 2 by the extremal-palette rule, while depths zero and one were already binary at the wall. This proves the leading-one property for every such finite prime prefix. It is a condition on the *original* half-gaps, not a claim that cap four holds globally or a new cap on general difference rows.

**The sharp local cutoff also holds at cap four.** For any cone above prime 5 whose raw half-gaps never exceed 4, the depth-two row is capped at 2 by the same mod-3 argument. To have an apex 2 at depth t≥4, the extremal-palette rule applied to that depth-two row forces its entire section to be even. On the raw input parity tape this is the equation e_i=e_(i+2), by Rule 90 at depth two. So there are only three cases:
- All half-gaps are odd: the cap-three argument just proved gives cooling at depth four.
- All are even: they lie in {2,4}; above 3 their nonzero mod-3 advances have opposite orientations and must alternate. The second difference is zero.
- The parities alternate: the only adjacent opposite-parity values that could give first difference 3 are 1 and 4. Those have the same mod-3 advance and cannot be adjacent above prime 3. Hence every first difference is 1, and again the second difference is zero.

Starts at 3 or 5 also cause no exceptions: at 3 the leading-cell argument above applies directly. At 5 the initial half-gaps (1,2,1) have alternating parity, forcing the third case if a hot apex at depth ≥4 were possible. The depth-three example (3,3,1,3) occurs in both caps. Thus depth four is the exact uniform cooling depth for actual consecutive-prime cones under either top cap, not just a finite-prefix record.

Independent cap-four replay: among all words with lengths 5–10 over {1,2,3,4}, I checked the 5,153 whose marked sites avoid covering residues mod 3 and mod 5. All have binary apices. The proof applies to unbounded depths under the stated cap.
