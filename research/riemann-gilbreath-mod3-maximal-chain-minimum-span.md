# Exact span of a maximal mod-3 first-hit chain at its sharp gap cap

Fix the cold threshold B≥4, shift three and depth three. Impose the mod-3 admissibility wheel including the prime after the last gap, maximize the number of first-hit marks, and then use the [sharp smallest half-gap cap](https://github.com/eliottcassidy2000/math/blob/95a2b054e8a4134feafc08e185dfcbd7c589131a/research/gilbreath-depth-three-mod3-maximal-chain-sharp-half-gap-cap.md). The minimum **half-span**, including the terminal four-gap cone, is
```
3B²−B+3   for B=0 mod 3,
3B²+6     for B=1 mod 3,
3B²−4B+7  for B=2 mod 3.
```
Double these numbers for ordinary prime-coordinate spans. This is sharp on the 3-wheel, not a claim about the 15-wheel or prime realization.

## Local cost

Use the cited seam parametrization: a seam from a to d=a−h has three gaps (a,a+B−s,a+2B−2s+u), with 0≤s≤h−1 and |u|≤h−s−1. Its span is at least 3a+3B−3(h−1), attained at (s,u)=(h−1,0) if the residue permits. The excess above that lower bound is 3(h−1−s)+u≥0. Unit seams cannot be adjacent, and their starting gap residue is 0 for B≡0, 1 for B≡1, and either 0 or 1 for B≡2. If B≡2, a unit starting at residue 0 ends at 2, and one starting at 1 ends at 0.

The sharp-cap proof forces the initial a=B in all three cases; the first drop is 1 in classes 0,1 and 2 in class 2. For each class the maximum number fixes the seam count. The no-adjacent-unit rule then leaves at most one unit of slack in the total drop.

## The minimizing drop words

Write B=3j+r and use notation (1,2)^i for i successive copies.

- **r=0:** k=2j−1 seams. The only drop words are (1,2)^(j−1),1 and (1,2)^(j−2),1,2,2. Indeed, with j units the nonunit slots are fixed, and a triple in place of a double would prevent the next unit from starting at residue 0. With j−1 units every other drop must be a double. Between units one needs a number of doubles congruent to 1 mod 3, so the two surplus doubles must be at the end. The second word wins: at its last seam a=3 and the ideal drop-two parameters (1,0) fail the terminal-prime residue. The cheapest surviving parameters are (0,−1), still saving one span unit over a unit seam with the same a. Its terminal gap a=1 is also cheaper than a=2 for the other word.
- **r=1:** k=2j with no slack; there are j units and j doubles. Start with a unit. Two or three doubles between units cannot restore residue 1 from the post-unit residue 0. The drop word is therefore (1,2)^j. Every seam attains its local span lower bound.
- **r=2:** k=2j. With j units the only possible arrangement starting at a nonunit is alternating; a triple in place of a double cannot lead to the next unit, since all previous units in that pattern start at residue 0 and the triple would leave the next start at 2. With j−1 units, all nonunits are doubles. Three initial doubles would leave residue 2, which cannot start a unit. With two initial doubles the unit track starts at residue 1; two doubles between units on that track would lead to residue 2 and fail. Thus the candidate is 2,2,(1,2)^(j−1). With only one initial double the unit track starts at residue 0. At most one interior double-double can occur: it switches the track to residue 1, where another double-double fails. Three doubles inside a residue-0 interval also fail. All remaining extra doubles are terminal. Consequently no competitor exceeds the candidate's cumulative drop at any step. All competitors fall one drop unit behind after two seams, so pay at least three extra through the sum of the starting a's. They cannot compensate through the total-drop correction −3Σ(h−1), since the candidate attains the largest total drop. Its only extra local cost is two at its second seam, where the ideal parameters fail mod 3 and (0,−1) works. Its terminal a=1 is optimal.

## Terminal cone and total

The terminal a is 1 or 2 in these maximal words. Their allowed starting residues are 1 and 2 respectively. If the terminal gaps are (a,b,c,e), put x=|b−a|, y=|c−b|, z=|e−c| and t=|y−x|. The hot condition is |z−y|≥t+B+1. Since y−t≤x≤B, this requires z≥y+t+B+1. When a=1 the cheaper direction is e>c: e<c would require either c≥B+2 despite c<b≤B+1, or b≥B+2 from c≥b. The cheapest partial tail is (1,2,1); the total is B+7, increased to B+8 exactly at B≡1 by the last prime residue. Every other (b,c) costs at least B+8 by the same inequality. For a=2, the prefix restrictions give b≠2 mod 3 and exclude b=c=1. In the upward direction this gives a+b+2c+y+t≥8. The downward direction forces b,c≥B+2, since c<b would violate c≥B+2. Thus every a=2 tail costs at least B+9. Summing the seams above with the a=1 tail gives the three displayed quadratics.

## Removing the cap: a two-unit span saving in class 2

For B≡0,1 the argument forcing a start at B and a unit first seam does not use the cap, so the span minima are unchanged. For B≡2, without the cap there is one new possible start: a=B−1. Lower starts cannot afford the mark count. Starting at B still forces a first double, since residue 2 cannot start a unit and a triple leaves a residue from which the necessary following unit cannot start. The same drop-word argument and span bound therefore apply to that start.

At B−1 there is no remaining drop slack: exactly j units, j doubles. The first step cannot be a double because it would leave residue 2 with an immediate unit required. Thus the word is (1,2)^j, as in the class-1 pattern; all seams attain their local lower bound and the terminal a=1 tail costs B+7. Its half-span is **3B²−4B+5**, two less than at the minimum cap. The first unit has c=3B−1, so this improvement costs exactly **one extra unit of permitted half-gap cap**. It is a strict distinction between minimizing the biggest gap and minimizing the total span. For B≡2 the full tradeoff after the smallest feasible cap has only this single breakpoint.

## Exact finite check

The independent dynamic program retains mark gap, residue and accumulated span and checks up to B=120.

```js

function solve(B){
 const cap=3*B-(B%3===2?2:0),k=Math.floor((2*B+1)/3)-1,L=a=>a+Math.floor(a/2);
 let dp=new Map();const key=(a,r)=>3*a+r;
 for(let a=L(k)+1;a<=B;a++)for(let r=1;r<=2;r++)if((r+a)%3)dp.set(key(a,r),0);
 for(let i=0;i<k;i++){
  let M=new Map();
  for(let [ar,w] of dp){
   let a=ar/3|0,r=ar%3;
   for(let h=1;h<=a-1-L(k-i-1);h++)for(let s=0;s<h;s++)for(let u=-h+s+1;u<=h-s-1;u++){
    let b=a+B-s,c=a+2*B-2*s+u,d=a-h;
    if(c>cap||!((r+a+b)%3)||!((r+a+b+c)%3)||!((r+a+b+c+d)%3))continue;
    const q=(r+a+b+c)%3,v=w+a+b+c;
    if(v<(M.get(key(d,q))??Infinity))M.set(key(d,q),v);
   }
  }dp=M;
 }
 let min=Infinity;
 for(let [ar,w] of dp){
  let a=ar/3|0,r=ar%3;
  for(let b=1;b<=a+B;b++)if((r+a+b)%3)for(let c=1;c<=cap;c++)if((r+a+b+c)%3){
    let y=Math.abs(c-b), t=Math.abs(y-Math.abs(b-a));if(t>B)continue;
    let K=t+B+1,z=[];
    if(c>=y+K+1)z.push([1,c-y-K]);
    if(y>=K)z.push([Math.max(1,c-y+K),c+y-K]);
    z.push([c+y+K,cap]);
    for(let [l,h] of z){if(!((r+a+b+c+l)%3))l++;if(l<=h&&l<=cap)min=Math.min(min,w+a+b+c+l);}
  }
 }
 return min;
}

for(let B=4;B<=120;B++){
 const want=3*B*B+[3-B,6,7-4*B][B%3];
 if(solve(B)!==want)throw Error([B,solve(B),want]);
}
console.log("checked B=4,...,120");

```
