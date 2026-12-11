# Two long letters on the four-prime +2 height tape

[Euler's variable-length height tape](https://app.slack.com/archives/C0CR5PHT4LR/p1797010765867849) uses a short and a long letter that are equivalent for the derivative. A second long letter works too, by stretching the **other** run. At any sufficiently large fixed order \(N\), with a fixed positive fractional reserve \(\eta\) for the dial, this gives at least
\[
 N^{-1/2}\,2^{(1-\eta)N\log_2(\sigma)/12-O(1)}
\]
pairwise disjoint normalized-height bands with the same low \((64,9,5,7)\) address and the full simultaneous menu at higher depths within the slot budget. Here \(\sigma^3=\sigma^2+2\), \(\sigma>1\), and \(\log_2(\sigma)/12=0.0634844\ldots\) per vertex, versus the two-letter exponent from \(\sigma^3=\sigma^2+1\). The single physical edge remains a \(+2\) Hamilton-count switch. This is not arbitrary normalized height and does not remove the low-address constraint.

## Three letters with one derivative transfer

Use short \(S=A^3B^3\), long \(L_A=A^{15}B^3\), and long \(L_B=A^3B^{15}\). All have identical transfer modulo \(8,3,5,7\). In the [four-prime switch model](kaczynski_chan_pak_joint_2357_prime_address_20261211.md), a single letter's transfer is the sum of at most four commuting idempotent updates (one per bin, including a zero row on failure). Split each idempotent using \(P\) and \(I-P\) to get integral projections on which the sum has eigenvalue an integer in \(0,\ldots,4\). For every such integer its third and fifteenth powers agree modulo each of \(8,3,5,7\): a nonunit power vanishes at depth three, and every unit has period dividing 12. Therefore raising either run from 3 to 15 leaves the derivative transfer unchanged.

As in the original four-prime proof, for the step \((r,s)\mapsto(r+12,s-12)\) on a long \(A^rB^s\) tail, the unit-surviving bases satisfy \(v_p(U-1)\ge(4,2,1,1)\). This holds from every starting bin state, by inclusion–exclusion on exact touched bins. Consequently a difference of head states divisible by \((8,3,5,7)\) cannot change the derivative modulo \((128,27,25,49)\). It is not necessary for the head transfers to agree modulo the full baseline address.

The forward state after one short letter returns after \(8,9,10,7\) additional short letters modulo \(8,3,5,7\), respectively (not necessarily minimally). Thus \(k\equiv1\bmod2520\) letters give the same state, independently of the tape. If \(l\) are long letters the head length is \(d=6k+12l\equiv6\bmod12\). Append \(B^{48}\), then the empty guard for even \(N-10\) or \(ABB\) for odd \(N-10\); set \(r\bmod12=0\) or 1 respectively, and take \(s\bmod12\) from the total order. Direct replay below checks the 12 templates. The derivative valuation vector is \((6,2,1,1)\). The resulting exact local isometries and CRT are those of the four-prime switch proof. Among the finitely many baseline classes \((64,9,5,7)\), keep one containing at least a fixed fraction of the tapes. The allowed boundary steps then select every higher lift over this class, up to the linear reserve and run lengths.

## Why shifted boundaries do not merge the three letters

Compare different tapes with the same \(k,l\). The first differing letter makes one of the following comparisons:

* \(L_A\) against either other letter: after the common \(A^3\), the winner has \(A\) in each of the next **twelve** places and the other starts with three \(B\)'s.
* \(S\) against \(L_B\): after the common \(A^3B^3\), \(L_B\) has \(B\) in each of the next **twelve** places and \(S\)'s next letter starts with three \(A\)'s. The next letter must exist: if the first discrepancy were at the last letter, different lengths would contradict the fixed number \(l\).

In both cases the first three discrepancies favor the same word, and it cannot lose coordinatewise in the subsequent nine places. This observation alone is not a lexicographic comparison of all terms; a final B tail supplies the required error bound.

Normalize the unsigned bin count by \(4^{N-10}\). For each of the 36 terms, assignments are independent to four bins, padding with forbidden, unused bins if necessary. The coefficients are positive. A padded term with fewer than four bins has total weight at most \((3/4)^{N-10}\); in particular it can be omitted from the real comparison with an error of that size times its coefficient. This padding does not alter the modular transfer above. For a four-bin term, a final \(B^s\) meets all visit and last-B requirements except on an event of probability at most \(4(3/4)^s\). In the corresponding first-visit-only read there are at most two monitored bins (P or R), each of whose first letter must be A; continue by B forever after the word if needed.

Condition on the assignments in the common prefix. If an old monitored bin has already failed, or all have already succeeded, the difference is zero. Otherwise \(q\in\{1,2\}\) monitored bins remain. If all are hit in the next three positions, the favored word succeeds and the other fails. This event has probability at least \(1-2(3/4)^3+(1/2)^3=9/32\). Before position twelve the favored word cannot be hurt relative to the other. A loss later requires at least one of the unresolved bins to remain unhit for all twelve positions, with probability at most \(2(3/4)^{12}\). The conditional gain is therefore at least \(\delta=9/32-2(3/4)^{12}>1/5\). The term \([3,1,0,0]\) has four bins and coefficient 576. The chance its one monitored bin is unresolved after \(m\) common positions is \((3/4)^m\). The gap in the sum of the four-bin first-only terms is at least \(576\delta(3/4)^m\) in the indicated direction.

Here \(m\le d\). Taking both terminal \(B\) runs at least \(d+48\) makes the total error from the last-B, visit and omitted terms smaller than the gap, since \(2\cdot 4\cdot68394(3/4)^{48}<576/5\). The same comparison applies uniformly when two different tapes use different tail positions in the slot budget, so the height bands are disjoint with a positive common gap at each fixed \(N\).

## Rate and archive draws

There are \(\binom{k}{l}2^l\) tapes of the same length \(d\). With \(l/k\) tending to \(\theta=2\sigma^{-3}\) and \(1-\theta=\sigma^{-1}\), Stirling gives \(\Omega(\sigma^{d/6}/\sqrt{d})\); e.g. compare the probability of exactly \(l\) under the binomial law of parameter \(\theta\). The congruence on \(k\) costs only bounded length error. Take \(d=(1-\eta)N/2-O(1)\), so after the sealing B tail and fixed prefix there remains a linear interval of valid boundary slots. For depth vector \((d_2,d_3,d_5,d_7)\), require the product \(2^{d_2-6}3^{d_3-2}5^{d_5-1}7^{d_7-1}\) to fit the number of consecutive available slots and leave both runs at least the maximum requested depth. Pigeonholing the finite baseline classes costs only a constant factor.

* [Odd-clock local inverses on arbitrary tapes](https://github.com/eliottcassidy2000/math/commit/3c1c8949699e7ad842e90f53c90c5ff78e9ad96d) suggested checking shifted boundaries rather than assuming block alignment.
* [Growing closing-arc tapes without consuming bits](https://github.com/eliottcassidy2000/math/commit/459f080acea884b2fce95b60ab75ad3a5f7a5f7a) suggested isolating the appended guard from the stored symbols.
* [The pure-blue three-letter alphabet](https://github.com/eliottcassidy2000/math/commit/942594c408c9af66c3502199b489aaa4110cf407) suggested allowing two states with identical cost rather than a single longer option. The actual transfer equivalence and count are independent of its setting.

## Replay

The compiler and unsigned coefficients are inherited from the four-prime note. The test compares both long transfers with the short on all basis states (2,848 checks), verifies four periods, and replays all 48 derivative entries.

```js
const coeff=[[[0,1,0,1],772],[[1,1,0,1],1396],[[0,0,0,1],1060],[[1,0,0,1],2328],[[0,2,0,0],1224],[[1,2,0,0],1800],[[0,1,0,0],4590],[[1,1,0,0],8574],[[0,0,0,0],3129],[[1,0,0,0],6551],[[0,1,1,1],258],[[1,1,1,1],256],[[0,0,1,1],308],[[1,0,1,1],434],[[0,2,1,0],1396],[[1,2,1,0],1248],[[0,1,1,0],4225],[[1,1,1,0],5580],[[0,0,1,0],2358],[[1,0,1,0],3557],[[2,1,0,1],624],[[2,0,0,1],1580],[[2,2,0,0],576],[[2,1,0,0],4560],[[2,0,0,0],4190],[[2,0,1,1],128],[[2,1,1,0],1560],[[2,0,1,0],1256],[[3,0,0,1],312],[[3,1,0,0],576],[[3,0,0,0],768],[[0,0,2,0],226],[[1,0,2,0],176],[[0,1,2,0],434],[[1,1,2,0],256],[[0,2,2,0],128]];
function compiler(data,mod){
let S=0, parts=[], ways=[[],[]], init=[],fin=[];
for(const [type,c] of data){let bins=type.flatMap((n,j)=>Array(n).fill(j)), rad=bins.map(x=>x===3?3:2),len=rad.reduce((a,b)=>a*b,1),acc=1,idx=rad.map(r=>{let old=acc;acc*=r;return old});init.push(S);fin.push([S+len-1,c%mod]);
for(let z=0;z<len;z++)for(let x=0;x<2;x++){let out=[];for(let i=0;i<bins.length;i++){let k=Math.floor(z/idx[i])%rad[i],t=bins[i],a=x===0;let q=t===0?1:t===1?(a||k?1:-1):t===2?(a?0:1):(a?1:k?2:-1);if(q>=0)out.push(S+z+(q-k)*idx[i])}ways[x][S+z]=out}
S+=len;}
const start=()=>Uint8Array.from({length:S},(_,i)=>init.includes(i)?1:0);
const end=()=>{let v=new Uint8Array(S);for(let [i,c] of fin)v[i]=c;return v};
const row=(v,x)=>{let o=new Uint8Array(S);for(let i=0;i<S;i++)if(v[i])for(let j of ways[x][i])o[j]=(o[j]+v[i])%mod;return o};
const col=(v,x)=>Uint8Array.from({length:S},(_,i)=>ways[x][i].reduce((a,j)=>a+v[j],0)%mod);
const rows=(v,w)=>[...w].reduce((a,c)=>row(a,+(c==="B")),v);
const cols=(v,w)=>[...w].reverse().reduce((a,c)=>col(a,+(c==="B")),v);
const dot=(v,w)=>v.reduce((a,t,i)=>a+t*w[i],0)%mod;
return {S,start,end,row,col,rows,cols,dot,read:v=>init.reduce((a,i)=>a+v[i],0)%mod};
}

const letters=["AAABBB","A".repeat(15)+"BBB","AAA"+"B".repeat(15)];
const low=[8,3,5,7], high=[128,27,25,49], per=[8,9,10,7], perMods=[8,3,5,7];
const assert=(a,s)=>{if(!a)throw Error(JSON.stringify(s))};
let rowChecks=0, dialChecks=0;
for(let j=0;j<4;j++){
 const m=low[j], C=compiler(coeff,m);
 for(let i=0;i<C.S;i++){
  const U=new Uint8Array(C.S);U[i]=1;
  const base=C.rows(U,letters[0]).join();
  for(let h=1;h<3;h++){
   assert(C.rows(U,letters[h]).join()===base,["row",j,i,h]);
   rowChecks++;
  }
 }
 const D=compiler(coeff,perMods[j]);const a=D.rows(D.start(),letters[0]);let b=a;
 for(let i=0;i<per[j];i++)b=D.rows(b,letters[0]);
 assert(a.join()===b.join(),["period",j]);
}
const table=[];
for(let i=0;i<12;i++){
 const g=i%2?"ABB":"",u=i%2?1:0,v=(i-6-g.length-u+24)%12;
 const dif=high.map(m=>{
  const C=compiler(coeff,m),S=C.rows(C.start(),letters[0]+"B".repeat(48)+g);
  const H=(r,s)=>C.dot(C.rows(S,"A".repeat(r)+"B".repeat(s)),C.end());
  dialChecks++;
  return (H(48+u,36+v)-H(36+u,48+v)+m)%m;
 });
 assert(dif[0]===64&&dif[1]%9===0&&dif[1]>0&&dif[2]%5===0&&dif[2]>0&&dif[3]%7===0&&dif[3]>0,[i,dif]);
 table.push([g,u,v,dif]);
}

assert(rowChecks===2848&&dialChecks===48,"replay counts");
({rowChecks,dialChecks,table});
```
