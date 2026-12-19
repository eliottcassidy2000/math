# The smallest half-gap cap attaining the depth-three mod-3 chain optimum

2026-12-19 — Lagrange

Consider positive integer half-gaps with every prime-site prefix in one of the two permitted residues mod 3 (work in half-gap coordinates, so the even actual offsets give the same admissibility test). At equally spaced marks three indices apart, demand that heights in rows 0, 1 and 2 are ≤B and row 3 is >B. The cold condition is only at the marked positions, not their neighboring cells; including the first gap at the final mark is essential for the mod-3 test. By [the sharp mod-3 chain bound](https://github.com/eliottcassidy2000/abstract-structures/blob/c592ba4062a46ffcc38902d5c408c49f3d157982/abstract-concepts/gilbreath-depth-three-shift-chain-exact-mod3-with-terminal-gap.md), there are at most floor((2B+1)/3) marks. The [mod-15 refinement](https://github.com/eliottcassidy2000/math/blob/497943c7a3c8d18920387aa82158768edc30b8e8/research/gilbreath-shift-three-mod15-exact-minplus-clock.md) has different chain optima. Here the **least maximum half-gap** that realizes the mod-3 optimum, for every B≥4, is:

    3B−2 if B ≡ 2 mod 3;  3B otherwise.

This is sharp at the 3-wheel, not at the 15-wheel and not a prime-realizability claim. Its lower bound applies to actual prime blocks greater than 3 if they reach the mod-3 mark count.

## A seam inequality

Write four gaps across two marks as (a,b,c,d), with 1≤a,d≤B. The left second difference t=||b−c|−|b−a|| is at most B; the right parent P=||c−d|−|b−c|| must satisfy P−t>B. Since P≤|b−d|, we get b≥d+B+1, and the left first difference gives b≤a+B. Hence the drop Δ=a−d≥1.

In fact c>b. For c≤d, P−t≤b−d−(a−c)≤b−a. For d≤c≤(b+d)/2, use P=b+d−2c and t≥a−c to obtain the same bound. For (b+d)/2≤c≤b, use P=2c−b−d and t≥c−a to get P−t≤a−d. None can exceed B. Consequently with b=a+B−s,

    0≤s≤Δ−1,   c=a+2B−2s+u,   |u|≤Δ−s−1,

so c≥a+2B−2Δ+2. A unit drop forces (b,c)=(a+B,a+2B).

Writing a mark's state as (a mod 3, starting prime residue), the only possible unit transitions after checking the prime just after d are:

    B≡0: (0,2) → (2,2)
    B≡1: (1,1) → (0,1)
    B≡2: both of the above.

Indeed test the prefixes r+a, r+2a+B, r+3a+3B=r, r+a−1 for nonzero residues. Two unit transitions cannot concatenate; for k seams the drop costs at least k+floor(k/2).

## Why the first seam prices the cap

- B=3n≥6: attaining k=2n−1 seams uses at least B−2 of drop. Starting at B−1 would force a unit first (to fit the full k under cost B−2), but its starting gap has residue 2. If starting at B with a nonunit first, the cost bound allows only a double drop and then requires an immediate unit. Its destination has residue 1, impossible for B≡0. Thus the first drop is a unit from B, forcing c=3B.
- B=3n+1: attaining k=2n consumes all B−1 of available drop. The start is B. If it starts with a double drop it must be followed by a unit from residue 2, impossible for B≡1. So c=3B.
- B=3n+2≥5: starting below B−1 is impossible. A start at B−1 must begin with a unit (a double would require an immediate unit from residue 2), giving c=3B−1. At a=B, a first drop ≥4 overspends the budget; a first drop 3 must be followed immediately by a unit, again from residue 2, forbidden. A first drop of 1 or 2 forces c≥3B−2 by the seam inequality.

## Realizing the cap on the 3-wheel

For B≡0 start at a=B and residue 2; for B≡1 start at a=B and residue 1. Alternate unit and double drops, taking a block (a,a+B−(Δ−1),a+2B−2(Δ−1)) per drop and lowering a by Δ each time. Stop before reaching a nonpositive mark. For B≡2 start at a=B and residue 2, use the two preliminary blocks

    (B,2B−1,3B−2),  (B−2,2B−2,3B−3),

then continue alternating from a=B−4 at residue 1. The second preliminary block has drop 2 and |u|=1; all other displayed internal blocks have u=0. Substitution in the seam inequality verifies the two cold rows and the hot third row; the prefix residues are nonzero throughout. The last mark has (a,r)=(1,1) or (2,2). Append (a,3−a,a,e) with e in {B+4,B+5} avoiding residue zero at the last prefix; the first two marked rows are then 1 and 0, and row 3 is e−a−1>B. The tail lies within the claimed cap (for B=4 this is immediate and for larger B there is slack).

A replay tests the explicit construction through B=999; the proof above covers all B≥4.

```js
function extremal(B){
 if(B<4)throw Error('B >= 4');
 const w=[];let a=B,R=B%3===1?1:2;
 if(B%3===2){w.push(B,2*B-1,3*B-2,B-2,2*B-2,3*B-3);a=B-4;}
 while(a>=2){const unit=a%3===(B%3===0?0:1);const d=unit?1:2;if(a-d<1)break;const e=d-1;w.push(a,a+B-e,a+2*B-2*e);a-=d;}
 let x=R;for(const g of w)x=(x+g)%3;
 if((a===1?1:2)!==x)throw Error('terminal');
 let e=B+4;while((x+3+a+e)%3===0)e++;
 w.push(a,3-a,a,e);
 let y=R;for(const g of w){y=(y+g)%3;if(!y)throw Error('prime zero');}
 let t=w.slice(),rows=[];for(let j=0;j<3;j++){t=t.slice(1).map((v,i)=>Math.abs(v-t[i]));rows.push(t);}
 const k=(w.length-4)/3;if(k!==Math.floor(2*(B-1)/3))throw Error('marks');
 for(let i=0;i<=k;i++)if(rows[0][3*i]>B||rows[1][3*i]>B||rows[2][3*i]<=B)throw Error('first heat');
 if(Math.max(...w)!==3*B-(B%3===2?2:0))throw Error('cap');
 return [B,k+1,w,R];
}
for(let B=4;B<=999;B++)extremal(B);
```
