# Radius 16 is the first equal-area chord triple with counts H,H+2,H+4

The [older coupled-switch census](https://github.com/eliottcassidy2000/math/blob/6ffd1bf3a2d3cf55fa15b30da53c8ac6e6bf414c/research/chord-cap-coupled-switch-interaction-and-finite-triple-exclusion.md) ruled out triples through radius 15, including edits not built from copies of one exchange. Extending the same strict chord–circle sandwich gives an exact triple at the first new radius, **R=16**, with area **149** and single-apex Hamilton counts **915,908,645**, **915,908,647**, **915,908,649**.

Use the full bit words below, with 0 a left step and 1 a down step. The printed row endpoints give independent certificates for the diagram. Each satisfies x+y≥16 and x²+y²≤256; their coordinate sums all equal 149.

| Full word | Row endpoints, from 1 to 16 |
|---|---|
| 01110011111001000001011011100001 | 15,15,15,13,13,13,13,13,11,6,5,5,4,4,4,0 |
| 01110110001101011010001110010001 | 15,15,15,14,14,11,11,10,9,9,8,5,5,5,3,0 |
| 01110110001101100110001110010001 | 15,15,15,14,14,11,11,10,10,8,8,5,5,5,3,0 |

The witness check below counts contributed weights by literal pairs of positions, independently of the prefix accumulator used by the older search. The distinct boards therefore give an actual step-two progression, not just cancellation of mixed switch terms. The minimal radius uses the prior exact exhaustive exclusion through 15.

## Why ordinary collar inflation keeps only two of these three

For interior word u of each printed word 0u1, attach the same (10)^a collar on both ends as in the older radius-144/1440 construction. Splitting cross inversions into left-to-middle and middle-to-right shows the change in differences is
`
[2(4^a−1)/3] · Δ(A(u)+B(u)),
`
where A is binary value and B is reverse-complement value. The first and last bits of each u are the same, so seam adjacency bonuses are unchanged. The full printed words have A+B equal to 3,967,545,106; 3,966,760,738; 3,966,760,738. Consequently the last pair keeps its difference 2 under this inflation, but the first gap becomes 2−392184·[2(4^a−1)/3]. For a≥1 the inflated triple therefore no longer has three consecutive odd counts. This explains specifically why the radius-16 witness does not simply transport to radii 144 or 1,440 using the old symmetric collar. It neither rules out a different larger-radius triple nor is a statement about Collatz descent.

```js
const W=["01110011111001000001011011100001","01110110001101011010001110010001","01110110001101100110001110010001"];
const A=s=>BigInt("0b"+s), B=s=>A([...s].reverse().map(x=>x==="1"?"0":"1").join(""));
const verify=(s,R)=>{
 let x=R,y=0,area=0,H=1n;
 for(const b of s){if(b==="0"){x--;continue;}y++;area+=x;
  if(x+y<R||x*x+y*y>R*R||x<0)throw Error("chord/circle");
 }
 if(x||y!==R)throw Error("endpoint");
 for(let i=0;i<s.length;i++)if(s[i]==="1")for(let j=i+1;j<s.length;j++)if(s[j]==="0")
  H+=(1n<<BigInt(j-i-1))+(j===i+1?1n:0n);
 return [area,String(H),String(A(s)+B(s))];
};
const want=[[149,"915908645","3967545106"],[149,"915908647","3966760738"],[149,"915908649","3966760738"]];
if(JSON.stringify(W.map(s=>verify(s,16)))!==JSON.stringify(want))throw Error("witness");
```

## The next odd radius also wins

The same exact search, split into area bands to bound memory, finds a second certificate at R=17, area 153. These full words give H=2,616,312,451, 2,616,312,453, 2,616,312,455, respectively, by the same direct coordinate and inversion replay.

```
0101110100011011000111001100101001
0101011010101011100001101100110001
0101011001010110101110011000110001
```

Here the three A+B values are pairwise distinct (13,441,931,886; 13,544,211,910; 13,551,631,302), so neither consecutive +2 gap is preserved by the ordinary symmetric collar. Thus the phenomenon occurs on both radius parities, but these two witnesses alone do not imply persistence on either parity.
