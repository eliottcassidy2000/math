# A large thirteen-wheel crown cannot contain both a five-set and an eight-set

**Result.** A crown of size at least 188 is a family on weights 5,6,7 *or*, after complement, on weights 6,7,8. The four-central-weights theorem alone allowed both exceptional weights. At size 195 this reduction and the [ordinary-bank exclusion](https://github.com/eliottcassidy2000/math/blob/e6b8bbf662991ab4006e7d06c96f14e599d274ab/research/gilbreath-thirteen-wheel-195-excludes-ordinary-clean-bank.md) show that precisely one shore is nonordinary. The unrestricted 166–195 bracket is not lowered here.

## Two fixed marked rows

Suppose the family contains a five-set A and an eight-set B. Write C=Bᶜ and j=|A∩B|. The directed differences force 0≤j≤3. The four ordered atoms A∩C, A∩B, C∖A, B∖A have sizes (5−j,j,j,8−j). If another row has type (a,b,c,d), the two marks force
```
a+b ≤ 3     c+d ≥ 2     a+c ≥ 2     b+d ≤ 6.
```
Under the [four-central-weights theorem](https://github.com/eliottcassidy2000/math/blob/25cd615e03b95b77adbf14c8c25fb080653ac6cb/research/gilbreath-crown-puncture-four-forces-four-central-weights.md), also 5≤a+b+c+d≤8 at the size of interest.

## One chain budget per named slice

A budget chooses a subset of the four atoms as the named part, fixes one target intersection with it, and chooses immediate lower or upper shadows. The unnamed part has size n. A row with u unnamed elements, already matching the target intersection, contributes u/C(n,u−1) on the lower side or (n−u)/C(n,u+1) on the upper side. A row with one extra or one missing named element contributes 1/C(n,u) for each possible named deletion or insertion that reaches a target in the grouped slice. Other rows contribute nothing. The shadows in each fixed slice are antichains by the two directed differences, so random maximal-chain masses sum to at most 1 there. Grouping named targets with the same atom counts multiplies that budget by the product of the relevant binomial coefficients.

For each j the replay gives nonnegative integer multipliers and a divisor. Every legal row type consumes at least the divisor. The total charged capacity therefore gives:
```
intersection j     other-row types     capacity / divisor    total cap after adding A and B
0                    10                  15680 / 92                       172
1                    32                1803720 / 10000                    182
2                    72                1774044 / 10000                    179
3                    94                1795474 / 10000                    181
```
The j=0 certificate already covers all weights; the other three use the central-weight restriction and are only invoked for a putative family of size at least 188. The multipliers were found computationally; the proof below only needs integer arithmetic and does not rely on the optimizer.

This removes an entire inventory dimension for the frontier search. One can orient the crown so the high shore is all seven-sets, hence E=0 and its exact named pair sum is 21y. The only exceptional rows to place are low five-sets.

## Exact certificates

A budget index is [named-atom bit mask, target counts in increasing bit order, sign], with −1 for a lower shadow and +1 for an upper shadow. The second entry of each budget is its integer multiplier.
```js
function C(n,k){if(k<0||k>n)return 0;if(k===0)return 1;return C(n-1,k)+C(n-1,k-1);}
function verify(j,W,den,central){
 const M=[5-j,j,j,8-j],L=360360;
 function value(w,m,v,s){
   let u=0,k=0,miss=-1,d=0;
   for(let i=0;i<4;i++)if(m>>i&1){let z=v[k++]-w[i];if(z){if(z!==s||miss>=0)return 0;miss=i;}}
   else{u+=w[i];d+=M[i];}
   let a=miss<0?(s<0?u:d-u):(s<0?w[miss]:M[miss]-w[miss]),b=C(d,u+(miss<0?s:0));if(!a)return 0;
   if(!b||L%b)throw Error('scale '+[a,b,L,d,u]);
   return a*(L/b);
 }
 let cap=0,count=0,min=Infinity;
 for(const [[m,v],k] of W){let p=1,z=0;for(let i=0;i<4;i++)if(m>>i&1)p*=C(M[i],v[z++]);cap+=p*k;}
 for(let a=0;a<=M[0];a++)for(let b=0;b<=M[1];b++)for(let c=0;c<=M[2];c++)for(let d=0;d<=M[3];d++){
 let w=a+b+c+d;if(central&&(w<5||w>8)||a+b>3||c+d<2||a+c<2||b+d>6)continue;
 let z=W.reduce((z,[[m,v,s],k])=>z+k*value([a,b,c,d],m,v,s),0);
 if(z<L*den)throw Error('bad type '+[a,b,c,d,z,L*den]);min=Math.min(min,z);
 count++;
 }
 return [count,cap,den,2+Math.floor(cap/den)];
}
const certificates=[[0,[[[1,[2],-1],700],[[1,[3],1],700],[[8,[3],-1],15],[[8,[5],1],15]],92,false],[1,[[[3,[2,1],1],53967],[[3,[3,0],1],1957],[[5,[1,1],-1],1957],[[5,[2,0],-1],53967],[[7,[1,0,1],-1],39653],[[7,[1,0,1],1],14685],[[7,[1,1,1],-1],32772],[[7,[2,0,0],-1],13935],[[7,[2,1,1],1],13935],[[7,[3,0,0],1],32772],[[7,[3,0,1],-1],14685],[[7,[3,0,1],1],39653],[[11,[2,1,4],1],299],[[13,[2,0,3],-1],299],[[14,[0,1,3],-1],2154],[[14,[0,1,4],1],2154]],10000,true],[2,[[[3,[2,1],1],56917],[[5,[1,1],-1],56917],[[7,[0,1,2],-1],35203],[[7,[1,0,1],1],2018],[[7,[1,0,2],1],17161],[[7,[1,1,1],-1],6174],[[7,[1,2,1],-1],7547],[[7,[1,2,2],1],20702],[[7,[2,0,0],-1],20702],[[7,[2,0,2],-1],17161],[[7,[2,1,0],1],7547],[[7,[2,1,1],1],6174],[[7,[2,1,2],-1],2018],[[7,[3,0,1],1],35203],[[9,[1,2],-1],89],[[9,[2,4],1],89],[[10,[0,4],1],393],[[11,[1,0,5],1],1057],[[11,[1,2,1],-1],407],[[11,[1,2,3],1],39],[[11,[2,1,3],1],564],[[11,[2,1,4],1],688],[[11,[3,0,3],1],1480],[[11,[3,0,4],1],513],[[12,[2,2],-1],393],[[13,[0,2,2],-1],513],[[13,[0,2,3],-1],1480],[[13,[1,1,2],-1],688],[[13,[1,1,3],-1],564],[[13,[2,0,3],-1],39],[[13,[2,0,5],1],407],[[13,[2,2,1],-1],1057],[[14,[0,0,3],-1],125],[[14,[0,1,3],-1],352],[[14,[0,2,2],-1],532],[[14,[0,2,4],1],532],[[14,[1,2,3],1],352],[[14,[2,2,3],1],125]],10000,true],[3,[[[3,[1,0],1],9334],[[3,[1,2],1],1451],[[3,[2,1],1],66122],[[5,[0,2],-1],66122],[[5,[1,1],-1],1451],[[5,[1,3],-1],9334],[[7,[0,0,2],-1],2447],[[7,[0,1,2],-1],735],[[7,[0,1,2],1],1622],[[7,[0,1,3],1],11299],[[7,[0,3,2],-1],1930],[[7,[0,3,3],1],12283],[[7,[1,0,1],-1],6978],[[7,[1,0,2],1],293],[[7,[1,1,1],-1],11276],[[7,[1,1,3],-1],293],[[7,[1,2,1],-1],2843],[[7,[1,2,1],1],2843],[[7,[1,2,2],1],11276],[[7,[1,2,3],1],6978],[[7,[2,0,0],-1],12283],[[7,[2,0,2],-1],11299],[[7,[2,1,0],1],1930],[[7,[2,1,2],-1],1622],[[7,[2,1,2],1],735],[[7,[2,1,3],1],2447],[[10,[1,3],1],428],[[11,[0,1,2],-1],581],[[11,[1,0,2],-1],194],[[11,[1,0,4],1],2818],[[11,[1,1,1],-1],152],[[11,[1,2,2],1],918],[[11,[1,2,3],1],1609],[[11,[2,1,2],1],384],[[11,[2,1,3],1],1367],[[11,[2,1,4],1],892],[[12,[2,2],-1],428],[[13,[0,2,1],-1],892],[[13,[0,2,2],-1],1367],[[13,[0,2,3],-1],384],[[13,[1,1,2],-1],1609],[[13,[1,1,3],-1],918],[[13,[1,2,4],1],152],[[13,[1,3,1],-1],2818],[[13,[1,3,3],1],194],[[13,[2,2,3],1],581],[[14,[0,2,4],1],139],[[14,[1,2,2],-1],80],[[14,[1,2,3],1],80],[[14,[1,3,1],-1],139]],10000,true]];
const expected=[[10,15680,92,172],[32,1803720,10000,182],[72,1774044,10000,179],[94,1795474,10000,181]];
if(JSON.stringify(certificates.map(a=>verify(...a)))!==JSON.stringify(expected))throw Error('certificate');
```
