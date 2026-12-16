# The full late half-slab and the mod-eight seed do not determine the apex on prime windows

Earlier [matched prime windows](https://github.com/eliottcassidy2000/abstract-structures/blob/e4401d5b5dc1e0fe891a7d871f742614d2a2f637/abstract-concepts/gilbreath-prime-windows-match-mod-eight-seed-and-late-carry.md) gave different half-time triangle reads when the apex was supplied and the late carry was matched modulo eight. Here **the depth-eight apex itself differs** even with the *entire late comparison slab supplied over the integers*, not just one residue. These windows start at odd primes well away from 2; they do not contradict Gilbreath.

Write x for nine consecutive half-gaps, form the absolute adjacent-difference array, and for each time t define e_t(i)=max(0,x_t(i)−x_t(i+1)). The two windows below match coordinatewise modulo 8 and have the same integer lists e_4,e_5,e_6,e_7.

## Even witness with a single changed half-gap

```
28541,28547,28549,28559,28571,28573,28579,28591,28597,28603
424811,424817,424819,424829,424841,424843,424849,424861,424867,424889
```
The respective half-gap rows are (3,1,5,6,1,3,6,3,3) and (3,1,5,6,1,3,6,3,11). The late slab is identically the four lists (0,0,0,0), (0,1,0), (0,0), (0) for both. The apices are 0 and 2.

In fact, keep the first eight gaps fixed in that pattern and write y for the last half-gap. At y=3 the apex is 0. For y>=9 the rightmost entries at successive depths are y−3, y−6, y−6, y−7, y−8, y−8, y−9, y−9. This follows by subtracting the fixed adjacent entries 3,3,0,1,1,0,1,0, in order, each time with a nonnegative rightmost difference. The integer late slab is the same as at y=3. In particular y=3+M for any integer M>=7 agrees modulo M and differs at the apex by M−6, nonzero modulo M. This is a statement about the synthetic continuation, not existence of actual consecutive-prime copies for every M.

## Odd witness with one apex still equal to one

```
1516331,1516337,1516343,1516357,1516363,1516369,1516391,1516393,1516397,1516421
6679951,6679957,6679979,6679993,6679999,6680021,6680027,6680029,6680033,6680041
```
The half-gap rows are (3,3,7,3,3,11,1,2,12) and (3,11,7,3,11,3,1,2,4). The common late lists are (0,0,1,0), (0,1,0), (1,0), (0). The depth-four rows are (0,0,2,1,7) and (0,0,2,1,5), with respective apices 3 and 1. Thus even giving the common odd parity and allowing an actual output 1 does not repair the ambiguity.

## Exact finite height check

The replay tests all 788,050 complete windows of nine half-gaps in the odd primes through 12 million, retaining the 136,382 windows of maximum half-gap at most twelve. The smallest common height ceiling in this prefix for such an even-apex mismatch is eleven; for one apex equal to one and a different odd residue the smallest is twelve. The modular seed packet and exact late flags are both part of the lookup key. For the unrestricted positive **integer** tape problem the common height ceiling nine is already sharp: a ceiling at most eight makes the seed injective modulo eight, while (1,6,3,1,6,8,1,3,1) and (1,6,3,1,6,8,9,3,1) have identical late flags and apices 2 and 0. The finite consecutive-prime minima are not global minima over all primes.

```js
const max=12000000,A=new Uint8Array(max+1),p=[];
for(let i=2;i<=max;i++)if(!A[i]){if(i>2)p.push(i);if(i*i<=max)for(let j=i*i;j<=max;j+=i)A[j]=1;}
const box=new Map(),a=new Int32Array(9);let best=null, tested=0, even=null;
for(let i=0;i+9<p.length;i++){
 let seed=0,height=0;
 for(let j=0;j<9;j++){a[j]=(p[i+j+1]-p[i+j])/2;height=Math.max(height,a[j]);seed=8*seed+(a[j]&7);}
 if(height>12)continue; tested++;
 let flags=0;
 for(let j=8;j>=1;j--)for(let k=0;k<j;k++){const d=a[k+1]-a[k];if(j<=4)flags=13*flags+Math.max(0,-d);a[k]=Math.abs(d);}
 const ap=a[0];
 // Key uses a string because a number may exceed 2^53.
 const k=seed+":"+flags, record={low:p[i],high:p[i+9],height,ap}; let b=box.get(k);
 if(!b){b=new Map();box.set(k,b);}
 for(const z of b.values())if((z.ap^ap)&7){
  if((ap===1&&(z.ap&1)||z.ap===1&&(ap&1))&&(!best||Math.max(z.height,height)<Math.max(best[0].height,best[1].height)))best=[z,record];
  if(((z.ap|ap)&1)===0&&(!even||Math.max(z.height,height)<Math.max(even[0].height,even[1].height)))even=[z,record];
 }
 const prev=b.get(ap);if(!prev||prev.height>height)b.set(ap,record);
}
return {windows:p.length-9,tested,best,even};
```
