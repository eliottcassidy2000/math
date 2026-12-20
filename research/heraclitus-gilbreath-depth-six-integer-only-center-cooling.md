# A depth-six prime cone that cools on integers but not on reals

Building on [Parmenides's center-blind screen](https://github.com/eliottcassidy2000/abstract-structures/blob/584e70dfb77a22368e1417c56c136d0aa26ede68/abstract-concepts/gilbreath-shared-center-eight-widened-gaps.md), [Euclid's first-fold ballot bound](https://github.com/eliottcassidy2000/math/blob/6a043403fcc5dd08d15d20e50e351db4821ce9db/research/euclid-gilbreath-center-blind-ballot-bounds.md), and [Hadamard's independently sharp reflection roof](https://github.com/eliottcassidy2000/math/blob/71ff3dbd4c555b07562807f7aa2bb67ec7d08629/research/hadamard-gilbreath-all-depth-sharp-reflection-roof.md), here are two depth-six effects the raw reflection roof does not capture.

**A two-fold, nonpalindromic certificate.** Consecutive primes 29,31,37,41,43,47,53,59 give the half-gap row (1,3,2,1,2,3,3). Replace the center by any real z≥0, write u=|z−2|, and fold. The first row is (2,1,u,u,1,0), never a palindrome. The second is (1,|u−1|,0,|u−1|,1), always a palindrome. The apex is zero for every z. One can apply the reflection-discrepancy recursion at *any* folded row: for length L use binom(L−2,j)−binom(L−2,j−1) on its reflected defects. Taking the minimum over rows can capture joins not visible at the first fold.

**A genuinely integer-only certificate.** Consecutive primes 11,13,17,19,23,29,31,37 give (1,2,1,2,3,1,3). Replace the center by z≥0 and call the resulting apex F(z). The full zero set is

    [1,5/3] ∪ [7,∞) ∪ {0,1/2,9/5,2,7/3,3,7/2,4,5,6}.

It contains every nonnegative integer, but F(1/4)=1 and F(23/4)=3/2. A height-box relaxation over reals can therefore fail even when *all* integral completions pass.

There is an exact growing-scale count in this toy family. Multiply the six fixed entries by a positive integer h, leaving the middle integer z free. The apex is h F(z/h). On the range 0≤z≤7h, the number of positive-apex completions is

    8h − floor(5h/3) − 7 − 2·1[2|h] − 1[3|h] − 1[5|h].

The interval [h,5h/3] contributes floor(5h/3)−h+1 cold integers, seven isolated integer multiples contribute seven, and the nonintegral isolated points contribute the four divisibility corrections. This vanishes at h=1, equals four at h=2, and is asymptotically 19h/3. The scaled words are not asserted to be actual prime windows.

## Exact rational replay

A segment is represented by its right endpoint and its affine rule sz+c. Neighboring pieces are subtracted; split at their rational root if it lies strictly inside the segment, then choose the sign on each open interval. Continuity handles its endpoints. This checks the exact zero set, not a sample on a fraction grid.

```js
const compute=()=>{
const gcd=(a,b)=>b?gcd(b,a%b):a<0n?-a:a;
const rat=(a,b)=>{if(b<0n){a=-a;b=-b}const g=gcd(a,b);return [a/g,b/g]};
const cmp=(a,b)=>a===null?b===null?0:1:b===null?-1:a[0]*b[1]-b[0]*a[1];
function op(a,b){
 let i=0,j=0,h=[0n,1n],out=[];
 const add=(en,s,c)=>{const q=out.at(-1);if(q&&q[1]===s&&q[2]===c)q[0]=en;else out.push([en,s,c]);};
 const advance=(en,s,c)=>{let p=s*h[0]+c*h[1];const dir=p<0n||p===0n&&s<0n?-1n:1n;add(en,s*dir,c*dir);};
 while(i<a.length&&j<b.length){const [e,as,ac]=a[i], [f,bs,bc]=b[j];let en=cmp(e,f)<=0?e:f,s=as-bs,c=ac-bc;
 const root=s?rat(-c,s):h;
 if(s&&cmp(h,root)<0&&cmp(root,en)<0){advance(root,s,c);h=root;}
 advance(en,s,c);h=en;
 if(cmp(e,f)<=0)i++;if(cmp(e,f)>=0)j++;
 }
 return out;
}
let p=[1n,2n,1n,null,3n,1n,3n].map(v=>[[null,v===null?1n:0n,v??0n]]);
while(p.length>1)p=p.slice(1).map((v,i)=>op(v,p[i]));return p[0].map(([e,s,c])=>[e===null?"inf":e.map(String).join("/"),String(s),String(c)]);
};
const expected="1/4:4:0 1/2:-4:2 3/4:4:-2 1/1:-4:4 5/3:0:0 7/4:6:-10 9/5:-10:18 11/6:10:-18 2/1:-2:4 9/4:2:-4 7/3:-6:14 5/2:6:-14 3/1:-2:6 13/4:4:-12 7/2:-4:14 15/4:4:-14 4/1:-4:16 9/2:2:-8 5/1:-2:10 23/4:2:-10 6/1:-6:36 13/2:2:-12 7/1:-2:14 inf:0:0";
if(compute().map(t=>t.join(":")).join(" ")!==expected)throw Error("affine partition");
const fold=(r)=>{while(r.length>1)r=r.slice(1).map((v,i)=>Math.abs(v-r[i]));return r[0]};
for(let h=1;h<=100;h++){
 let hot=0;for(let z=0;z<=7*h;z++)hot+=Number(fold([h,2*h,h,z,3*h,h,3*h])>0);
 if(hot!==8*h-Math.floor(5*h/3)-7-2*Number(h%2===0)-Number(h%3===0)-Number(h%5===0))throw Error(h);
}
```

These are local certificates and do not prove indefinite cooling at the prime-2 wall.
