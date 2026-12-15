# The named-label observer in the actual Smith-4 and Smith-9 chambers

Use [Littlewood's two actual consecutive-prime chambers](https://github.com/eliottcassidy2000/math/commit/e48d21a5bbe8b1d1d91a453e0a44a066ce26fcfc). The inputs here range over their finite raw-admissible unit-residue profiles, including synthetic aliases: decide whether the saturated row vanishes. We compare marked prime labels with half-gap residues. All indices are zero-based. A fault is on a returned named read and each name can be read at most once.

| Chamber and read type | clean | one erasure, fixed | one erasure, adaptive | one lie |
|---|---:|---:|---:|---:|
| Smith 4, half-gaps mod 2 | 2 | impossible | impossible | impossible |
| Smith 4, prime labels mod 2 | impossible | impossible | impossible | impossible |
| Smith 4, prime labels mod 4 | 2 | 4 | 4 | impossible |
| Smith 9, half-gaps mod 3 | 2 | impossible | impossible | impossible |
| Smith 9, prime labels mod 3 | 2 | 4 | 3 | impossible |

In the Smith-4 chamber the two optimal clean prime-label pairs mod 4 are {1,5} and {3,7}. Their union is the unique four-label fixed bank for one erasure, and feedback cannot save a read. Prime labels mod 2 are all 1, so this alphabet is entirely blind. To test mod 4, lift each mod-2 half-gap vector with both possible starting odd classes; then x_(i+1)=x_i+2u_i mod 4. No additional constraint is imposed on that starting class.

In the Smith-9 chamber the 13-name prime-label mod-3 family admits the following three-read policy under one erasure. First read 11. If it survives, compare it to name 1, using name 3 if that second read is erased. If 11 is erased, compare names 0 and 12. Equality means the divided tie holds in both branches. Two reads cannot suffice against an erasure: one surviving name alone never decides. A fixed four-name example is {0,1,11,12}; there are sixteen minimal fixed banks. The raw half-gap family has an opposite-verdict pair differing in one coordinate, so it cannot get any erasure protection by reading more distinct gap names.

The replay enumerates the prime and gap words from the raw kernels and divided rows in the source; the literal tables below preserve that enumeration. A fixed bank succeeds at fault distance D iff it hits every opposite-verdict disagreement set at least D times. One known erasure requires D=2 and one possible lie D=3. Adaptive one-erasure costs use exact recursion on the surviving finite word set, available names and remaining erasures. If two opposite words have distance at most two even on all names, a single lie can construct a common transcript for them; feedback cannot help. This proves the distinctions in the table without assuming the alias words themselves are consecutive-prime windows.

```js
const rows=[[["000000000",true],["111000001",true],["010001010",false],["101001011",false],["010010100",true],["101010101",true],["000011110",false],["111011111",false],["000100000",false],["111100001",false],["010101010",true],["101101011",true],["010110100",false],["101110101",false],["000111110",true],["111111111",true]],[["000000000000","1111111111111",true],["000000000000","2222222222222",true],["000000000010","2222222222211",false],["000000000020","1111111111122",false],["000212010000","1111212211111",true],["121020010212","2121122211212",true],["000212010020","1111212211122",false],["000121020000","2222121122222",true],["000121020010","2222121122211",false],["212010020121","1212211122121",true]]];
const read4=rows[0].flatMap(([g,z])=>[1,3].map(a=>{const s=[a];for(const b of g)s.push((s.at(-1)+2*Number(b))%4);return [s.join(""),z]}));
const tests=[rows[0].map(([g,z])=>[g,z]),read4,rows[1].map(([g,s,z])=>[g,z]),rows[1].map(([g,s,z])=>[s,z])];
const pop=x=>{let n=0;while(x){x&=x-1;n++;}return n;};
function mask(a,b){let m=0;for(let i=0;i<a.length;i++)if(a[i]!==b[i])m|=1<<i;return m;}
function fixed(D,t){const n=t[0][0].length, dif=t.flatMap(([a,u])=>t.filter(([b,v])=>u&&!v).map(([b])=>mask(a,b)));
 let b=n+1,W=[];for(let m=0;m<1<<n;m++){let z=pop(m);if(z>b||dif.some(x=>pop(x&m)<D))continue;if(z<b){W=[];b=z;}W.push(Array.from({length:n},(_,i)=>i).filter(i=>m>>i&1));}
 return [b<=n?b:null,W];
}
function adaptive(t,s){
 let n=t[0][0].length,A=[...new Set(t.flatMap(([w])=>[...w]))], memo=new Map();
 function f(I,M,e){if(!I.length||I.every(i=>t[i][1]===t[I[0]][1]))return 0;
  const key=[I,M,e].join("|");if(memo.has(key))return memo.get(key);let ans=Infinity;
  for(let j=0;j<n;j++)if(!(M>>j&1)){
   let N=M|1<<j, cost=e?f(I,N,e-1):0;
   for(const a of A)cost=Math.max(cost,f(I.filter(i=>t[i][0][j]===a),N,e));
   ans=Math.min(ans,1+cost);
  }memo.set(key,ans);return ans;
 }
 return f(t.map((_,i)=>i),0,s);
}
for(const t of tests)console.log([1,2,3].map(d=>fixed(d,t)),adaptive(t,1));
```
