# Pass 178/223 — optimal sixteen-read distance-five universal integral trace bank

Manifest 000163 title only. Independent extension of [globally optimal thirteen-read bank](https://github.com/eliottcassidy2000/math/commit/8f937a56b7257046058b657b60d8ea1166432e6c).

**Theorem:** There exists a 16-row actual trace valuation bank on the saturated unsigned eight-dimensional kernel through width15871, such that deletion of ANY FOUR rows leaves primitive integral span. This is optimal over arbitrary raw integral linear reads with this universal prime requirement. Thus two lies, or one lie plus two erasures, admit exact recovery at every prime with16 reads.

## Stronger lower bound: rule out binary [15,8,5]
The radius-two Hamming bound rules out q<=14. At q=15 it permits a binary [15,8,5], but that code is impossible by the following elementary Fourier argument.

Suppose a parity-check matrix of rank7 with 15 columns has all sets of <=4 columns independent. Add zero to its column set, forming A⊂F2^7 of size16. All C(16,2)=120 unordered distinct pair sums are distinct and nonzero. Let D consist of zero and the seven missing nonzero pair sums, |D|=8. For a nontrivial binary character chi write S=sum_{d∈D−0} chi(d). Then
|Ahat(chi)|²=16+2 sum_{pair sums}chi=14−2S.
Since Ahat is even and |Ahat|²<=28, possible squares are only0,4,16. Hence Dhat=(16−|Ahat|²)/2 belongs to {8,6,0}, always nonnegative (also Dhat at trivial is8). Fourier inversion at zero shows that indicator_D is a nonnegative weighted average of characters, weights summing to1. For x∈D, every character of positive weight must equal1 at x; thus x,y∈D force x+y∈D. Therefore D is a subgroup of size8.

No two elements of A lie in the same coset of D; A is exactly one representative of each of sixteen cosets. In a linear splitting F2^7=F2^4×F2^3 it is the graph of a function f:F2^4→F2^3. For every nonzero character b of F2^3, Dhat(0,b)=0, so |sum_x (−1)^(b·f(x))|=4. Inverting this Fourier transform on the count of any output y, we get (16+4q_y)/8 where q_y is a sum of seven signs, hence odd. This is nonintegral, a contradiction. Thus binary distance5 requires at least16 rows for dimension8, stronger than the sphere packing lower bound alone.

## Actual optimal integral bank
Use shortened binary cyclic degree-eight polynomial x^8+x^5+x^4+x^3+1 at length17; its 16-coordinate shortened code has dimension8 and distance5 by exact enumeration. Map its row masks into actual trace valuation masks. Select the arithmetic lift preserving this skeleton and fixing odd-prime failures, as in pass177. The resulting 16 rows are:
[{"label":"70:2","row":["-115575","52886","4092","42875","13221","23116","21563","-3330"]},{"label":"57:857","row":["30408","-13900","-1079","-11289","-3478","-6094","-5677","865"]},{"label":"13:2","row":["537412","-245817","-19025","-199463","-61447","-107586","-100319","15446"]},{"label":"59:13","row":["434167","-198636","-15268","-161141","-49674","-86799","-81050","12456"]},{"label":"77:59","row":["-822651","376287","29032","305346","94092","164622","153566","-23561"]},{"label":"51:293","row":["-855033","391092","30172","317370","97791","171103","159613","-24488"]},{"label":"17:401","row":["-16662","7617","591","6185","1903","3336","3112","-476"]},{"label":"62:197","row":["156714","-71696","-5519","-58165","-17926","-31344","-29253","4500"]},{"label":"49:5","row":["-852675","390002","30109","316490","97522","170646","159174","-24417"]},{"label":"43:5","row":["604466","-276412","-21359","-224393","-69119","-121016","-112846","17261"]},{"label":"5:331","row":["-12720","5800","451","4729","1452","2553","2377","-352"]},{"label":"46:59","row":["194628","-88970","-6882","-72265","-22243","-38981","-36343","5555"]},{"label":"15:3","row":["-345918","158137","12242","128438","39538","69289","64585","-9888"]},{"label":"27:29","row":["-33102","15137","1174","12287","3783","6625","6180","-949"]},{"label":"39:19","row":["566594","-259210","-19955","-210291","-64817","-113321","-105767","16251"]},{"label":"36:19","row":["575462","-263242","-20287","-213590","-65827","-115121","-107423","16492"]}]
Binary masks: [89,204,94,41,131,113,30,76,133,156,108,248,98,186,252,116]. Binary weight populations: {"0":1,"5":24,"6":44,"7":40,"8":45,"9":40,"10":28,"11":24,"12":10}.
All 1820 four-deletion survivor sets span Z^8. This follows from exact maximal-minor gcd census; counts of primitive k-subsets for k9,10,11,12 are 7782/11440, 7426/8008, 4325/4368, 1820/1820. The latter count supplies the desired universal local guarantee. There is no dependence on a presumed statistical success of the code search.

## Exact independent replay
Set rows to the above list's second field row arrays.
```js
let R=rows.map(r=>r.map(BigInt));
function gcd(a,b){a=a<0n?-a:a;b=b<0n?-b:b;while(b)[a,b]=[b,a%b];return a}
function det(M){M=M.map(r=>r.slice());let s=1n,prev=1n;for(let k=0;k<7;k++){let i=k;while(i<8&&!M[i][k])i++;if(i===8)return 0n;if(i!==k){[M[i],M[k]]=[M[k],M[i]];s=-s}let p=M[k][k];for(let i=k+1;i<8;i++)for(let j=k+1;j<8;j++)M[i][j]=(p*M[i][j]-M[i][k]*M[k][j])/prev;prev=p;for(let i=k+1;i<8;i++)M[i][k]=0n}return s*M[7][7]}
let pop=new Uint8Array(65536),G=Array(65536).fill(0n);for(let i=1;i<65536;i++)pop[i]=pop[i>>1]+(i&1);
for(let m=0;m<65536;m++)if(pop[m]===8)G[m]=gcd(det(R.filter((x,j)=>m>>j&1)),0n);
for(let k=9;k<=12;k++){let good=0;for(let m=0;m<65536;m++)if(pop[m]===k){let x=0n;for(let j=0;j<16;j++)if(m>>j&1){x=gcd(x,G[m^(1<<j)]);if(x===1n)break}G[m]=x;if(x===1n)good++}console.log(k,good);}
```
All actual rows evaluated from Newton recurrence for trace orders<=80 and valuation primes<=2000, then paired with saturated kernel coordinates. The catalogue had4981 nonzero rows and198 distinct binary masks. The QR shortened skeleton provided a way to search without accidental binary loss; first ternary-safe bank with one remaining odd failure was replaced by another with all integral conditions satisfied.

Archive roots: [Sidon set growth exponent](https://github.com/eliottcassidy2000/math/commit/daeddef8350f85e0cde0b20b4cbc1c71f990faaa), [parity-resolved Walsh repair floors](https://github.com/eliottcassidy2000/math/commit/0f09123bd271f03809dbbadf6aca30e5d49afc22), [sphere packing and forbidden Hamilton values](https://github.com/eliottcassidy2000/math/commit/7207e482906555e51f7315f95ef5b63c5349bb62). This ties the user's sphere-packing / binary matrix / tournament dictionary to an exact arithmetic tensor read budget. Next investigate distance6 through puncturing and extended skeletons, and whether an actual trace bank realizes that optimum.
