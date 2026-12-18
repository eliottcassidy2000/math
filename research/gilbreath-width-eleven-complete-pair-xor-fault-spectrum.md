# Complete width-eleven pair-XOR fault spectrum

The literal width-eleven Lucas mask has two shores of four free sites. Pair-XOR reports from a fixed bank of distinct pairs must separate relevant cuts: one shore intersects the cut oddly and so does the other. The full exact vector for required cut thresholds k=1,...,12 is
```
2, 4, 6, 8, 10, 12, 16, 19, 21, 24, 26, 28.
```
Beyond 12 the bank is impossible. For e lies and f flagged erasures set k=2e+f+1. Thus the lie-only budgets are **2,6,10,16,21,26** for e=0,...,5. This sharpens the low-fault result ([threshold four](https://github.com/eliottcassidy2000/math/commit/d891f7c628a4da77e2b029c2ce51a384cfec4818)) and incorporates Hadamard's [regular high band](https://github.com/eliottcassidy2000/math/commit/102cce1ca23517c739cfdec789a22d90f6f123ae) and [first extra omission](https://github.com/eliottcassidy2000/math/commit/27317b98f27e3fba41959c8e58432e44c7166c49). The intermediate 16 and 19 read rungs are settled by the following direct proof and compressed exhaustive certificate.

## Mixed-pair reduction and intermediate lower bounds

Let E denote the total edges and X the number of cross edges. For a in the first shore and b in the other, let I be their total degree within the shores, r_a,q_b their cross degrees, and D=r_a+q_b−2·1_(ab present). Opposite choices for b's shore give cut counts I+D and I+X−D. These cover every relevant cut at this size: up to complement the side takes one from the first shore and either one or three from the other. Require both counts ≥k.

Average over both choices and all a,b to get E≥2k (and attain it through k=6 by disjoint regular graphs on the shores). Averaging only the mixed pairs I+D gives E/2−X/8≥k, hence X≤4E−8k.

**k=7.** E≤14 is impossible since X≤0 and only 12 internal edges exist. At E=15, X is 3 or 4. With X=3 there is a cross-isolated site on each shore and their mixed cut is too small. With X=4 there is one missing internal edge. Each of its endpoints a must have D=2 for every b, since I=5. Summing over b gives 2r_a+4=8, hence r_a=2; the equations force q_b=2 on its two neighbors and zero elsewhere. Both endpoints have the same two cross neighbors and consume all four cross edges. A mixed pair of cross-isolated sites again defeats the bank.

**k=8.** E≤17 is impossible from X≤4E−64 and E−X≤12. At E=18, X is 6, 7 or 8.
- X=6: all internal edges are present and every D must be in [2,4]. Neither shore has a cross-isolated site, since then the opposite degrees must all be at least 2. Each shore has a degree-one vertex and every degree-one vertex's neighbor must have degree at least 3. Both shore degree sequences must therefore be (3,1,1,1). All cross edges are between a degree-three vertex and degree-one vertices of the other shore. The two degree-three vertices form a nonedge with D=6, impossible.
- X=7: the two endpoints of the missing internal edge have I=5 versus all opposite vertices, so each needs D≥3 throughout its cross row. The row sum 2r+7 is at least 12, so both have cross degree at least 3. Another vertex on that shore is cross-isolated, yet needs all four opposite degrees ≥2. Impossible.
- X=8: two internal edges are missing. If disjoint on the same shore, all four vertices there have internal degree two and need D≥3 against every opposite vertex. Row sums force all four cross degrees exactly two and every D exactly three. This would require q_b=1+2·1_(ab present) for every a, so all rows are identical and the cited column degrees cannot hold. If the missing edges meet, the affected degree-one vertex needs all D≥4, so its cross degree is four and all opposite cross degrees are two. The two degree-two vertices need cross degree at least three each, exceeding eight in total with the degree-four vertex. If there is one missing edge on each shore, each lower-internal-degree vertex needs D≥4 against low vertices and D≥3 against high vertices. Row sums force each low vertex's cross degree ≥3. The two high vertices on each shore have cross degrees summing to at most two; the high-high mixed cuts force both to have degree exactly one with no high-high edges. The four low-low cross edges are now all present, and every low vertex has one high neighbor. Such an edge has I=5 and D=3+1−2=2, impossible.

The attaining masks for k=7 and k=8 are 214206431 and 268371847 respectively in the edge encoding below. All other rungs are independently checked by the same replay, without assuming the mathematical history.

## Reduced exhaustive replay

Permute the four labels inside each shore and use the eleven canonical induced graphs per shore. Exchange the shores to order the two canonical representatives. No restrictions are placed on the cross graph beyond these coordinate changes. Exactly 66·2^16=4,325,376 candidate graphs remain. Check one representative per complementary pair of relevant cuts, exactly 32. This is a complete finite enumeration, not a sample or a prime computation.

```js
const pc=u=>{u>>>=0;u=u-((u>>>1)&0x55555555);u=(u&0x33333333)+((u>>>2)&0x33333333);return((((u+(u>>>4))&0x0F0F0F0F)*0x01010101)>>>24)};
const E=[];for(let i=0;i<4;i++)for(let j=i+1;j<4;j++)E.push([i,j]);const Ed=E.concat(E.map(([i,j])=>[i+4,j+4]));for(let i=0;i<4;i++)for(let j=4;j<8;j++)Ed.push([i,j]);
const perms=[];for(let i=0;i<4;i++)for(let j=0;j<4;j++)for(let k=0;k<4;k++)for(let l=0;l<4;l++)if(new Set([i,j,k,l]).size===4)perms.push([i,j,k,l]);
const index=(i,j)=>E.findIndex(([x,y])=>x===Math.min(i,j)&&y===Math.max(i,j));
const canon=[];for(let G=0;G<64;G++){let m=G;for(const p of perms){const gp=E.reduce((s,[i,j],k)=>s|(((G>>k)&1)<<index(p[i],p[j])),0);m=Math.min(m,gp);}if(m===G)canon.push(G);}
const cuts=[];for(let t=0;t<128;t++)if((pc(t&15)&1)&&(pc(t>>4)&1))cuts.push(Ed.reduce((s,[i,j],k)=>s|((((t>>i)^(t>>j))&1)<<k),0));
const best=Array(13).fill(29),witness=Array(13).fill(0);
let n=0;for(const a of canon)for(const b of canon)if(b>=a)for(let c=0;c<65536;c++){const u=a|(b<<6)|(c<<12),m=pc(u);let k=13;n++;for(const C of cuts){k=Math.min(k,pc(u&C));if(k<=0)break;}if(m<best[k]){best[k]=m;witness[k]=u;}}
for(let k=11;k>=0;k--)if(best[k]>best[k+1]){best[k]=best[k+1];witness[k]=witness[k+1];}
const decode=w=>Ed.filter((_,j)=>(w>>j)&1);
if(String(best)!=='0,2,4,6,8,10,12,16,19,21,24,26,28'||n!==4325376||cuts.length!==32)throw Error('census');
return {canon,cuts:cuts.length,n,best,witness};
```

## Archive links

- [The shared-edge tetrahedral book](https://github.com/eliottcassidy2000/math/commit/05e285d45098e60fdc8cacf2f8c79c88bd881da5) prices fixed and adaptive one-lie reads with a shared pair. Here the two four-site shores share only a trusted total parity, so their crossing edges become a separate cost.
- [The one-third Gray collar](https://github.com/eliottcassidy2000/math/commit/f3b674e2fe248d4664427d165e70f08d66dfe290) uses the Lucas mask to certify an earliest physical zero. The same mask picks the two shores, but the current finite certificate concerns information recovery rather than integer first hits.
- [Binary Golay crown incidence](https://github.com/eliottcassidy2000/math/commit/c61b4c0e7803f449c4cb796bd658585e9adab2a3) uses marked duad incidence and intersections. The mixed-pair reduction above likewise keeps actual pairs, rather than only total cross-edge counts.
