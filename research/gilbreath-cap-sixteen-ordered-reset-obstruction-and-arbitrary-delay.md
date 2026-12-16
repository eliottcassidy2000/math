# Ordered dyadic resets first fail at cap sixteen

Extend the [cap-eight ordered reset](https://github.com/eliottcassidy2000/math/blob/58b5d9eed8a881e315679f3b420101df2e7156d3/research/gilbreath-cap-eight-ordered-two-reset-and-wall-machine.md) and the [cap-six two-tap collar](https://github.com/eliottcassidy2000/abstract-structures/blob/700ef8eee2909b735ed303e0b8049315e1e91760/abstract-concepts/gilbreath-cap-six-odd-wall-two-tap-reset.md). Work with a top tape of even nonnegative entries at most H to the right of an initially unknown odd wall height in {1,3,…,H−1}. Driver c_t is the absolute-difference apex of the first t even entries. Update x→|x−c_t| for each possible initial x.

## Exact wall interval register

At every step the possible heights form one full interval of consecutive odd numbers [l,u]_odd. The driver c is even. The new upper endpoint is max(|l−c|,|u−c|); the lower is min(|l−c|,|u−c|) when c is outside the interval and 1 when it is inside. This follows from the two monotone arms of absolute value and remains true after the image has become a singleton. In particular, a two-candidate interval {v−1,v+1} merges iff the next driver equals v. A visit of one trajectory to 1 is not such a certificate.

## Smallest failure of the ordered successive valuation drops

For powers of two H≤8, the cap-four maximal-colour proof and cap-eight ordered-two-drop proof give synchronization once the last ordered valuation drop appears (cap two starts with only one possible x). At H=16 the input (8,4,14) has successive valuations 3,2,1 but produces drivers (8,4,6), not (8,4,2). The successive wall intervals have 8,4,2,2 candidates, the final pair being {3,5}. The other length-three tape with these exact descending valuations that fails is (8,12,2). To check exhaustiveness, the first entry is 8, the second is 4 or 12 and the third one of 2,6,10,14. The first two drivers are always 8 and 4. The third is |4−|a₂−a₃||: it equals 6 in those two cases, 2 otherwise. This is the shortest possible failure of the three-mark condition. The two first ordered half-cuts do extend to every larger dyadic cap by scaling the cap-eight *driver* proof, then applying its scaled exact drivers to the full interval of odd starting heights. Scaling (8,4,14) by a power of two yields a third-stage nonshrink at every larger dyadic cap.

## Positive even tapes with any chosen late reset, including never

Use (8,4,14,4,4,…). Its drivers beginning at time 4 repeat (6,4,4,6). Each group of four acts as the identity on {3,5} and no intermediate pair merges. The first row on the even interior starts with (4,10,10) and then has a zero tail. Under the 3-cell map (a,b,c)→(|a−b|,|b−c|,c), the cycle is

    (4,10,10) -> (6,0,10) -> (6,10,10) -> (4,0,10) -> (4,10,10).

After n copies of 4, append 2 if n=0,1,2 mod 4 and append 8 if n=3 mod 4. The final driver is respectively 4,2,2,2. In each phase it is exactly the midpoint of the two surviving heights, so the first forced reset happens at this final position and lands at 1. This supplies every desired extra wait n≥0, with strictly positive even inputs. To verify the appended-driver formula for n≥1, the last first-row cell is h=|4−v| (v the new entry) after n−1 zeros to the right of (4,10,10). Its extreme path is unchanged until it reaches position 3, where it takes the value |10−h| at depth n+1. At depth n+2 the changed cell in position 2 is the absolute difference of that and the unchanged position-2 entry of the cycle at depth n+1. The final position-1 difference uses the unchanged position-1 entry at depth n+2. The four phases give the stated drivers (n=0 is a direct four-leaf fold). This demonstrates no forced deadline even after the valuation-one mark is present. It does not claim permanence after a reset.

## A literal consecutive-prime check, away from the leading wall

The consecutive primes (167191,167197,167213,167221,167249) have half-gaps (3,8,4,14), whose apex is 5. The consecutive primes (432893,432907,432923,432931,432959) give (7,8,4,14), whose apex is 3. Thus both surviving states occur on actual local prime collars with the same marked suffix, rather than having been invented via free choices of drivers. The other shortest obstruction (8,12,2) cannot be a late half-gap triple: its four prime positions modulo 3 cover every class (use offsets 0,16,40,44). None of this controls the first-prime leading wall or supplies arbitrary prime copies of the positive periodic tape.

## Replay
```js
const ck=x=>{if(!x)throw Error("wall check failed")};
const apex=a=>{while(a.length>1)a=a.slice(1).map((x,i)=>Math.abs(x-a[i]));return a[0]};
const hist=(a)=>{
 let w=[1,3,5,7,9,11,13,15],r=[];
 for(let l=1;l<=a.length;l++){const c=apex(a.slice(0,l));w=[...new Set(w.map(x=>Math.abs(x-c)))].sort((a,b)=>a-b);r.push([c,w]);}
 return r;
};
const bad=[];
for(const b of [4,12])for(const c of [2,6,10,14]){
 const r=hist([8,b,c]);
 if(r[2][1].length>1)bad.push([8,b,c]);
}
ck(JSON.stringify(bad)==="[[8,4,14],[8,12,2]]");
for(let n=0;n<=80;n++){
 const a=[8,4,14,...Array(n).fill(4),n%4===3?8:2],r=hist(a);
 ck(r.slice(0,-1).every(x=>x[1].length>1));
 ck(r.at(-1)[1].join()==="1");
}
const prime=x=>{if(x<2)return false;for(let d=2;d*d<=x;d++)if(x%d===0)return false;return true};
for(const [p,expected] of [
 [[167191,167197,167213,167221,167249],5],
 [[432893,432907,432923,432931,432959],3]
]){
 let k=0;
 for(let j=p[0];j<=p.at(-1);j++)if(prime(j))ck(j===p[k++]);
 ck(k===p.length);
 const a=p.slice(1).map((v,i)=>(v-p[i])/2);
 ck(apex(a)===expected);
}
console.log("cap-sixteen driver and prime-block checks pass");
```
