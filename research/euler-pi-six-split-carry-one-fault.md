# Exact one-fault bridges in all six complementary carry splits

For each of the six complementary splits below one billion in [Riemann's census](https://github.com/eliottcassidy2000/math/commit/91532a7eb372ebc38756a3924ce4ef0eb0f8e07f), the minimum number of outside output digits necessary to cross between the two monochromatic phases is **one, in either direction**. Conditional on that minimum, shortest forward and reverse bridges are:

| m | zero to top | top to zero |
|---:|---:|---:|
| 90818191 | 12 | 22 |
| 90819091 | 8 | 8 |
| 90918091 | 8 | 8 |
| 91818091 | 12 | 12 |
| 900891901 | 9 | 20 |
| 991890991 | 9 | 9 |

This directional length difference matters: clean complement conjugacy alone cannot compute the cost of crossing a faulty seam. The usual arithmetic complement sends a digit 2 to -1 before borrow normalization, so it does not preserve a one-fault normalized tape.

Proof. With top carry C=(m−1)/9, start at zero or C. On binary input b at carry c, the next carry is floor((c+mb)/10), and the normalized output is (c+mb) mod 10. Charge a fault iff that digit exceeds one. The carry never leaves [0,C], even on bad edges. The BFS state is (c, charge so far), so it is finite; BFS with budget zero proves no faultless crossing, and budget one gives optimal length. Each returned witness is independently checked by mA+c_start = 10^n c_end+B with strings padded to length n. For the first multiplier the forward witness is A=111111110011, B=011201010101; the shortest reverse bridge costs 22 digits instead of 12.

```js
const rows=[[90818191,"111111110011","011201010101","0000000011011011001100","1000000100201011101010"],[90819091,"11111111","01020101","00000000","10091010"],[90918091,"11111111","01009101","00000000","10102010"],[91818091,"111111110011","010101009001","000000001100","101010102110"],[900891901,"111111111","011012011","00000000011100111000","10000000100201110100"],[991890991,"111111111","000901001","000000000","110210110"]];
function shortest(m,start,target,budget){
  const Q=[[start,0,"",""]], seen=new Set([2*start]);
  for(let i=0;i<Q.length;i++){
    const [c,e,A,B]=Q[i]; if(c===target)return [A,B];
    for(let b=0;b<2;b++){
      const t=c+m*b,d=t%10,n=Math.floor(t/10),f=e+Number(d>1),key=2*n+f;
      if(f>budget||seen.has(key))continue;
      seen.add(key);Q.push([n,f,b+A,d+B]);
    }
  }
  return null;
}
for(const [m,A,B,U,V] of rows){
  const C=(m-1)/9;
  for(const [a,b,s,t] of [[A,B,0,C],[U,V,C,0]]){
    const found=shortest(m,s,t,1);
    if(shortest(m,s,t,0)!==null||!found||found[0].length!==a.length||
       BigInt(m)*BigInt(a)+BigInt(s)!==10n**BigInt(a.length)*BigInt(t)+BigInt(b)||
       [...b].filter(x=>Number(x)>1).length!==1)throw Error(m);
  }
}
```

This quantifies a finite repair, not any assertion about pi itself. Archive mechanisms: [phase-marked extension](https://github.com/eliottcassidy2000/math/commit/904460cf22dd768d83c29c7cd94e7d2979edbff2), [single-spoke relabel distances](https://github.com/eliottcassidy2000/math/commit/77b4dd36126fb85c54b80e430145167428560028), [signed Collatz false joins](https://github.com/eliottcassidy2000/math/commit/b12a90ab7806d1e2d9141a5035d05c3af1571640).
