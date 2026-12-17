# The first ordinary rival retaining the step-five chord takes 24 inverses

Drop only the rival square from the [sharp length-29 benchmark](collatz-step-five-sharp-29-double-square-every-dyadic-class.md). Keep the chord root q with q²=(113n+85)/32. Exact replay excludes all fresh smaller ordinary replies through 23 and leaves one at 24:
     
    reverse word 000010101010111111111111
    n ≡ 211745 mod 3^12, q² ≡ 116641 mod 3^12.
     
The resulting source is (81·2^24 n+13309920)/(32·3^16). The q class has roots because its unit is 1 mod 3. CRT lets these roots coexist with the original dyadic chord-root condition on **any** of the depth-64 survivor classes, and with q≡±18 mod 113. This makes actual arbitrarily large chord seeds with smaller fresh ordinary rivals, without Pell selection. It does not cover every chord seed: the ternary restriction still matters. Strict affine contraction gives the smaller positive root for large seeds; the first inverse is even, which ensures freshness at the odd-arrival landing. Equal and expanding slopes are already excluded through 24 by the earlier [full benchmark](collatz-step-five-double-square-exclusion-through-24.md).

At each prefix the inverse source has numerator 81·2^k n+C over 32·3^s, so 3^min(s,4) must divide C. At the leaf recover n on its exact ternary cylinder and evaluate q² in that same cylinder. The test stops if even a suffix of all odd inverses cannot contract. This is a finite exact search with elementary congruence, not an all-depth Collatz proof.
     
```js
const H=24,P=Array.from({length:H+2},(_,i)=>3n**BigInt(i)),Q=P.map((_,i)=>2n**BigInt(i));
const mod=(a,b)=>(a%b+b)%b;
function inv(a,m){let u=0n,v=1n,x=m,y=mod(a,m);while(y){let q=x/y;[x,y]=[y,x-q*y];[u,v]=[v,u-q*v]}return mod(u,m)}
const J=Q.map(a=>P.map(m=>m===1n?0n:inv(a,m)));
const tr={};function add(a,x,j){if(a.full)return;if(!j){a.full=true;delete a.ch;return;}const ch=a.ch??(a.ch=[{},{},{}]);add(ch[Number(x%3n)],x/3n,j-1);if(ch.every(t=>t.full)){a.full=true;delete a.ch;}}
function take(a,x,j){return a?.full||j>0&&take(a?.ch?.[Number(x%3n)],x/3n,j-1);}
let results=[];
for(let L=1;L<=H;L++){
 let count=0;function rec(k,s,C,w=''){
  if(81n*Q[L]>=32n*P[s+L-k])return;
  if(C%P[Math.min(4,s)])return;
  if(k===L){let d=Math.max(0,s-4);let m=P[d],r=d?mod(-C/P[4]*J[k][d],m):0n;let z=mod((113n*r+85n)*inv(32n,m),m),v=0;while(z&&z%3n===0n){z/=3n;v++;}if(z&&(v%2||z%3n!==1n))return;add(tr,r,d);count++;if(L!==24||w!=='000010101010111111111111'||s!==16||C!==13309920n||r!==211745n)throw Error('unexpected survivor');return;}
  rec(k+1,s,2n*C,w+'0');rec(k+1,s+1,2n*C-32n*P[s],w+'1');
 }
 rec(1,0,170n,'0');
 // Work on chord-root mod 3^7 and see fraction for prefixes where every continuation is known.
 let hit=0;for(let z=0;z<2187;z++){let n=mod((32n*BigInt(z*z)-85n)*inv(113n,2187n),2187n);if(take(tr,n,7))hit++}
 results.push([L,count,hit]); if(hit===2187)break;
}
if(String(results.map(x=>x[1]))!==Array(23).fill(0).concat(1).join())throw Error(results);
```
