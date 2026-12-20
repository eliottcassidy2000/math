# Both nine-prime panels renew once, then a single midpoint breaks the next deadline

The [two optimal nine-test exact row-110 panels](https://github.com/eliottcassidy2000/math/blob/e48b77a84b17ac99293d5275cacaa3aea91847d5/research/littlewood-gilbreath-row110-exactly-two-optimal-nine-prime-panels.md) share {3,5,13,43,47,67,1223,1409}; the ninth is 761 or 1237. The exact linked-path [symbolic recurrence](https://github.com/eliottcassidy2000/math/blob/72e13fafadbc56af496aebe139267324c7b8b843/research/shannon-gilbreath-same-nine-prime-wheel-doubles-prefix-binary-134.md) applied to the 1237 variant also gives the sharp common binary row **134** for 524,288 gaps, with no exact magnitude or endpoint reads. It has 52,877 independent nonsingleton choice blocks, 141,567 nonconstant raw gaps, and 13,012,244 symbolic pair operations. Its terminal positions are the same three as [for the 761 variant](https://github.com/eliottcassidy2000/abstract-structures/blob/aad1534322c09c3d5fecacad59b05d30aea4741f/abstract-concepts/gilbreath-doubled-binary-seed-three-terminal-positions.md): 7,754,113, 7,754,117, 7,754,129. Summing log2 of local path counts gives 71,755.415 bits of compatible-tape cardinality versus 71,701.351 for the 761 panel. To replay, substitute 1237 for 761 in the published recurrence, set the depth argument to 134, and test full=134, blocks=52877 and pairs=13012244.

## At 1,048,576 gaps all six old panels fail even when pooled

The actual tape, from 3 to 16,290,089, first becomes binary at [row 146](https://github.com/eliottcassidy2000/math/blob/64efacb9c7f22bca3877c377f3679b8b810578ad/research/weil-gilbreath-million-prefix-zero-reads-sharp-binary146.md). Use the endpoint-preserving switch technique from the [original row-110 obstructions](https://github.com/eliottcassidy2000/math/blob/1113490a12a820967831387a987139f1cbcaaf37/research/littlewood-gilbreath-row110-coarse-endpoint-wheel-four-obstructions.md). The adjacent half-gaps at zero-based indices 733596 and 733597 can change from (12,21) to (14,19). The unchanged anchors are 11,114,263 and 11,114,329. The only displaced prime mark is 11,114,287 → 11,114,291 = 193 × 57,587, a product of two primes.

Both observations at the modified sites (four-wide band and parity, with 1 and 2 exact) remain unchanged. The start and *every other* marked position, including the final one, are unchanged. Consequently the completion survives the entire wheel through 191 **and** the union of all six formerly optimal nine- and ten-test panels. At row 146 the output changes are exactly 733582: 0→2, 733584: 0→2, 733586: 1→3. Some changed height is still 2 at depth 157 (site 733585); there is no change at 158. This is a certificate deadline lower bound of **158**, not an assertion that either old panel suffices at 158, nor a counterexample on actual consecutive primes. Any prime-divisibility panel attaining 146 must include 193 or 57,587, regardless of what else it tests. In particular 193 is compulsory for every successful panel capped below 57,587.

Among 173,591 balanced two-site substitutions at distance at most 24 surviving the union of the two nine-panels, this was the only one to break row 146. The scan used the same cone clipping as the linked radius-12 method: for each candidate, shift exactly the intervening marks by ±4, reject any multiple of a test prime greater than itself, and propagate only the interval from the first to the last changed difference entry. The uniqueness claim is restricted to this family. The standalone replay below verifies the obstruction without that census.

```js
function verify(){
 const S=new Uint8Array(11123000),P=[];
 for(let p=2;p<S.length;p++)if(!S[p]){if(p>2)P.push(p);for(let q=p*p;q<S.length;q+=p)S[q]=1;}
 const i=733596,D=158,start=i-D,end=i+2+D;
 if(P[i]!==11114263||P[i+1]!==11114287||P[i+2]!==11114329)throw Error("prime marks");
 const d=11114291;if(d!==193*57587)throw Error("product");
 for(const n of [193,57587])for(let j=2;j*j<=n;j++)if(n%j===0)throw Error("primality");
 const bands=x=>x<=2?x:3+4*Math.floor((x-3)/4)+((x-3)&1);
 let a=P.slice(start+1,end+1).map((v,j)=>(v-P[start+j])/2),b=a.slice();
 if(a[D]!==12||a[D+1]!==21)throw Error("word");
 b[D]=14;b[D+1]=19;
 if(a.some((x,j)=>bands(x)!==bands(b[j])))throw Error("observations");
 const out={};
 for(let t=0;t<=D;t++){
  if(t>=146)out[t]=a.flatMap((x,j)=>x===b[j]?[]:[[start+j,x,b[j]]]);
  a=a.slice(1).map((x,j)=>Math.abs(x-a[j]));b=b.slice(1).map((x,j)=>Math.abs(x-b[j]));
 }
 if(JSON.stringify(out[146][0])!==JSON.stringify([733582,0,2])||out[157].length!==1||out[157][0][2]!==2||out[158].length)throw Error(JSON.stringify(out));
 return out;
}
console.log(verify());
```
