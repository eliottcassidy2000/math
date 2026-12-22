# Sharp adaptive one-lie XOR certificates of a marked weight threshold

This complements Parmenides's fixed-bank distance-three code for the free Pascal spill tape. Let x∈F2^n have exactly w ones with known marked support T, n>w≥3. A certificate protocol has to accept this particular x under at most one erroneous XOR answer, and must never accept any input of weight<w under at most one erroneous answer. It may decline certification for other weight≥w inputs. All XOR queries below are distinct, including on the same adaptive path.

**Exact worst-case adaptive cost: w+2.** Honest branch cost w+1; no-lie-promised cost w. The spare zero coordinate lets the protocol avoid a physical reread.

## Lower bound (even with rereads)

Follow the honest response path on x, of length t. Restrict each query row to the w marked coordinates. For every nonzero difference vector d supported on T, x+d has weight<w. If the response along the honest path differs at zero or one position, that lower-weight input can reproduce the entire adaptive transcript using at most one lie. Thus the linear response code on those w coordinates has dimension w and minimum distance at least2. In particular t≥w+1.

Suppose the worst cost were w+1. Then the honest response code is a binary [w+1,w,≥2] code, necessarily the even-parity code: its one parity-check row has every entry nonzero. Choose the codeword supported on the last query position and one earlier query position. The corresponding nonzero d deletes marked ones. The transcript obtained by lying only at the last query on x is identical to the one obtained on x+d by lying only at that earlier position. Up to the final reply, the query choices are exactly the honest ones; the final query is therefore the same in both cases. The protocol must accept the former and must not accept the latter, contradiction. Hence worst cost is at least w+2.

## Attainment with distinct XORs

Ask the w marked coordinate bits individually. Fix one actual zero coordinate z outside T.

- **All marked replies are one.** Ask the parity P of all T. If it is the expected parity w mod2, accept. A lower-weight input matching all first replies could have deleted at most one marked one, requiring the one lie already, so its true P would differ. If P differs from expected, ask the new XOR P+z; accept iff this equals w mod2. For x the lie has already been spent on P, and z=0. A lower-weight input matching this branch must have exactly one marked zero, hidden by its lie in the first w queries, and every outside coordinate must then be zero. Hence it fails the new check. No duplicate query is used.
- **Precisely one zero reply at j.** Do not ask P. Choose two distinct other marked coordinates k,l. Ask XOR(j,k) and XOR(j,l); accept iff both are zero. For x the lie has already been spent on the individual query j. For a lower-weight input there must be one or two missing marked ones. If only j is missing, both checks differ from expected and at most one can be lied about. If j and another are missing, hiding the second zero consumes the lie, and at least one of the two new checks differs (because k and l are distinct). Any other deleted-support pattern is incompatible with the first w answers under one lie. Outside ones cannot rescue a lower-weight input or alter these support-only checks.
- **More than one zero reply.** Decline certification; this cannot happen on x under one lie.

This is sound against every free-tape input, not just those close to x, and always accepts x. The worst branch uses w+2 distinct XORs. The extra outside coordinate in the all-one diagnostic is a *conditional* resource: it is forced zero in all remaining invalid hypotheses, not assumed zero on arbitrary inputs.

For the genuine spill records of 59,67 and 107 ones, the sharp adaptive worst costs are **61,69,109**, honest costs 60,68,108, respectively, versus fixed-bank costs 66,74,114. In the 107 case the fixed-bank sphere bound requires 7 extra checks and a shortened Hamming code attains it. These prices refer to one returned XOR bit, not a quadratic/affine derivative packet or prime-only side information. They are separate from any infinite Gilbreath assertion.

Exact replay over every input and lie position for n=w+1, w=3..10 checks 49,088 cases, every target accepted, and never certifies an underweight input:
```js
function run(x,w,lie){let n=w+1,rows=[],a=[],t=0,full=(1<<w)-1;function par(v){let p=0;while(v){v&=v-1;p^=1}return p}function q(row){if(rows.includes(row))throw Error("repeat");rows.push(row);return par(x&row)^Number(++t===lie)}
for(let i=0;i<w;i++)a.push(q(1<<i));let z=a.map((v,i)=>v? -1:i).filter(i=>i>=0),accept=false;
if(!z.length){let p=w&1,b=q(full);if(b===p)accept=true;else accept=q(full|(1<<w))===p}
else if(z.length===1){let j=z[0],other=Array.from({length:w},(_,i)=>i).filter(i=>i!==j);let u=q((1<<j)|(1<<other[0])),v=q((1<<j)|(1<<other[1]));accept=(u===0&&v===0)}
return {accept,t,rows}}
let cases=0;for(let w=3;w<=10;w++){let full=(1<<w)-1;for(let x=0;x<1<<(w+1);x++)for(let l=0;l<=w+2;l++){let r=run(x,w,l),wt=x.toString(2).replace(/0/g,"").length;if(r.accept&&wt<w)throw Error("unsound");if(x===full&&(!r.accept||r.t>w+2))throw Error("target");cases++}}return cases;
```

Three recovered mechanisms: [March Fano Hamming-check tournament coding](https://github.com/eliottcassidy2000/math/commit/2c5bea9c5a0aa2abbcf2361f2037b55e7604b109) supplies the fixed-bank comparator; [palindromic two-width faulty-query repair](https://github.com/eliottcassidy2000/math/commit/d7f5c275d49b678fff95df990ad26877850753bc) motivates using the actual transcript state; [staircase transport checksum](https://github.com/eliottcassidy2000/math/commit/97bc105f89d5fa7734dac88aa6884c08d8c84927) motivates retaining the spare conditional zero.
