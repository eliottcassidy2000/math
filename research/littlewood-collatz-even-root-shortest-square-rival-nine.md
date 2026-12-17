# A shortest square rival on the even-root cooling rail: exactly nine shortcuts

Take the [even-root, second-cooling family](https://github.com/eliottcassidy2000/math/blob/b416b4af30f3a07fcce50a0b5d74e808e5d55b1c/research/littlewood-collatz-first-live-cooling-square-and-pell-veto.md): q>0 even with q≡±50 mod 145, u=(4q²+5)/145, seed n=16u−1, and marked landing y=(81u−1)/4. The immediate fresh source (27u−1)/2 is not square. This does not persist: **nine is the shortest length of a fresh smaller square rival anywhere on this family**. Infinitely many members attain nine. This is different from the [odd-root branch with a one-step square rival](https://github.com/eliottcassidy2000/math/blob/b081f639668b14c47f5209fc8e592ed8cdc47fc0/research/ramanujan-collatz-double-square-at-second-cooling.md).

## Shorter words

Start the reverse grammar on the fresh odd edge and represent each source as (a u+b)/d, initially (27u−1)/2. An even inverse replaces (a,b,d) by (2a,2b,d); an odd inverse replaces it by (2a,2b−d,3d). Necessary filters: height <16u−1 with u≥69; the odd square residue 1 mod 8 with u≡5 mod 16; and integrality (d/2)|(au+b), where u=(4q²+5)/145. An even square start can be stripped of its initial pairs of halvings until an odd square start remains, leaving the fresh final edge unchanged. Hence it is enough to consider odd squares.

An exact finite enumeration of the binary words leaves no candidate through seven inverses, and just one at eight: forward word 10111101, source (64u−15)/9. If the source is s² then 256q²−1305s²=1855. Modulo 7 this forces both q and s to vanish, since 3/4 is a nonsquare mod 7. But 1855 has valuation exactly one at 7, a contradiction mod 49.

## A nine-step Pell arm

The nine-step forward word 101111101 has source (128u−45)/27. For s² this gives 1024q²−7830s²=11770, or X²−870Y²=11770 with X=32q and Y=3s. Choose
```
X+Y√870=(140−3√870)(59+2√870)^(9+48j),   j≥0 .
```
The unit has norm 1. Modulo 192 its 48th power is 1+96√870, which fixes every pair with X even modulo 192. Applying its ninth power to (140,−3) gives X≡0 mod 64 and Y≡3 mod 6. Thus q is even, s odd, and reducing the norm relation modulo 145 gives the required q≡±50. Positivity and u≥69 hold already at j=0. The affine source is positive and strictly below n; all inverse steps are integral by the same reverse grammar (equivalently the odd inverse divisibility conditions successively follow from the final denominator). On the full Pell progression the nine moves realize the word, enter y by its odd edge, and meet y before a drop from the original seed.

There are infinitely many genuine first meetings between the two recorded paths, even with clocks unmatched. Each possible equality between preterminal affine heights eliminates at most one u unless it is an affine identity. Equal slopes in the reverse view force equal remaining lengths and equal odd counts by unique factorization. Equal offsets would then force equal suffix words: for a length-L forward word with a fixed number of odds the affine numerator constant is a sum of 2^i times powers of 3 over the odd positions i. Its 2-adic valuation identifies the first odd position; subtract its known contribution and repeat. The two paths have different final edge parities, so no nonempty suffix can give such an identity. The smallest Pell parameter in the displayed orbit gives q=3567728270920960790, s=1290211376718763981; direct replay verifies the first meeting.

## Exact short-bank certificate

```js
function inv(a,m){let [b,u,v]=[m,1n,0n];while(b){let q=a/b;[a,b]=[b,a%b];[u,v]=[v,u-q*v];}return (u%m+m)%m}
const mods=[49];
const rem=(x,M)=>Number((x%BigInt(M)+BigInt(M))%BigInt(M));
function gc(a,b){return b?gc(b,a%b):a}
const qv=Object.fromEntries(mods.map(M=>[M,Array.from({length:M},(_,i)=>i).filter(q=>[50,240].some(t=>(q-t)%gc(M,290)===0)).map(q=>(4*q*q+5)%M)]));
const squares=Object.fromEntries(mods.map(M=>[M,Array.from(new Set(Array.from({length:M},(_,i)=>i*i%M)))]));
function test(a,b,d){
 let m=d/2n,c=5n*a+b;
 if(a>=16n*d&&(16n*d-a)*69n<=b+d)return "height";
 if((c/2n*inv(m,8n)%8n+8n)%8n!==1n)return "dyadic";
 let A=4n*a,B=-(5n*a+145n*b),M=m;
 while(M>1n&&A%3n===0n&&B%3n===0n){A/=3n;B/=3n;M/=3n;}
 let ok=M===1n;if(!ok&&A%3n){let x=(B*inv(A,M)%M+M)%M;ok=!x;if(x){let v=0;while(x%3n===0n){x/=3n;v++;}ok=v%2===0&&x%3n===1n;}}
 if(!ok)return "ternary";
 for(let M of mods){let F=rem(145n*d,M),R=rem(a,M),S=rem(145n*b,M);let right=new Set(squares[M].map(z=>F*z%M));if(!qv[M].some(q=>right.has((R*q+S)%M)))return M;}
 return "pass";
}
let layer=[{a:27n,b:-1n,d:2n,w:"1"}];
for(let length=1;length<=8;length++){
 const next=[], survivors=[];
 for(const {a,b,d,w} of layer){
   const t=test(a,b,d);
   if(t==="pass")throw Error("short rival not excluded");
   if(t===49)survivors.push(w);
   next.push({a:2n*a,b:2n*b,d,w:"0"+w},{a:2n*a,b:2n*b-d,d:3n*d,w:"1"+w});
 }
 if(String(survivors)!==(length===8?"10111101":""))throw Error("last local bank");
 layer=next;
}
let X=140n,Y=-3n;
for(let j=0;j<9;j++)[X,Y]=[59n*X+1740n*Y,2n*X+59n*Y];
if(X%64n||Y%6n!==3n)throw Error("phase");
const q=X/32n,s=Y/3n,u=(4n*q*q+5n)/145n,n=16n*u-1n,y=(81n*u-1n)/4n;
function T(x){return x%2n?(3n*x+1n)/2n:x/2n;}
let p=n,z=s*s,bank=new Set(),w="";
if(z>=n||n+y!==q*q)throw Error("marks");
for(let j=0;j<6;j++){bank.add(p);p=T(p);}
for(let j=0;j<9;j++){if(bank.has(z)||z===y)throw Error("early meeting");w+=z%2n;z=T(z);}
if(p!==y||z!==y||w!=="101111101")throw Error("orbit");
```
