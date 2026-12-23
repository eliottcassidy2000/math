# Rule30 period256: new 410896-column witness, standalone 1523-bit receipt

Rotation 114/223, 000088 tree 0c7511129a28c21237743b25b55fdc6e9b0d3367. Manifest title only; independent concrete finite cellular-automaton proof.

## New physical result and closed root
The fifth resumed pass on root31464 gives a verified physical horizon **410896** post-defect columns (width410899 including initial 111, first period128 mismatch at physical address1152). This improves the old lower bound347495. Task436 remains open: cumulative split count 17912818732 nodes, 8956312103 leaves, 3173 complete tasks and one pending; two ties at current maximum. Therefore this is not an unrestricted upper bound.

Short root48677 (precursor length140) is completely exhausted at 9020789865 nodes, 4510394933 leaves, exact horizon287352 with two ties. This is a new largest *closed-root* horizon. It obeys N=2L−1. All 164 tasks are closed, and 560080 of all 560085 precursor roots are now complete. The five still pending are the long root, short roots118043,16360,24659,22674. Root118043's prior 5101996120 checkpoint visits replaced the shorter capped count; it is still open. Replacing overlapping prior visits, the known unique accounting is at least **83951652953** (65.262b old +7.912818732b long increase +7.450706800b for48677 +3.326094800b for118043). Other ongoing new counts are not added until known.

## Reproducible compact physical certificates
This session makes the previous codec fully stand-alone: neither original witness nor a checkpoint file is needed. The [decoder](https://github.com/eliottcassidy2000/math/blob/1ebf7397af488061310dbcf6bda6bf3f89548513/research/euclid-crypto088-rule30-standalone-receipt-decoder.cpp) regenerates the canonical period128 precursor list from the alternating start, selects band-local root31464, then depth2048 frontier task436. With H512 it uses the receipt to recover the named descendant. It requires the desired descendant path length as an argument. Compile with g++ -O3 -fopenmp -march=native. Feed the appropriate single binary-string line below to stdin and capture stdout.

| horizon | argument n | receipt bits | decoder calls | full physical width | SHA256 of output ASCII + LF |
|---:|---:|---:|---:|---:|---|
| 312094 | 308896 | 1177 | 149109358 | 312097 | 1e689ba0e3840573d2c92d210ca1f48984ebc92f403eaaaedf8bca8c7f8aa3b3 |
| 410896 | 407698 | 1523 | 196094047 | 410899 | ca4e81bf23193e4d4df113fee8ac38de142f768e99111535e9d5658d778bfad7 |

Both were independently executed from the receipts alone, with byte-identical output to the original physical witness, and both ended at a terminal same-period continuation state. The new 1523-bit receipt is only 191 packed bytes before metadata; decoded period256 width is410899. This is constructive, computational compression dependent on a known finite tree, not a general information-theoretic claim about arbitrary binary strings.

### Receipt A: 312094 (1177 bits)
```text
0110111001100000100111110100000010100000110010011000011010101011100110101011111101001110110001111110111001001000011101000001100101010110110100001010110111100101110010010100001011001010110011011100010001000111110110101110000100010111101010101011010001001010111100000011110011100010000000000010010010100000100110111111001100111100010010001101011011110111010100110110101101101111001110010111110001010110110101100010000100000101011011110011001101011000010110000010110011010011010101110100001001101001010000110000110101001110110001010001000001011011000101000100001001100100111101100111100000101101000010000110010101100111000101110110001011100011101111111101010001010111000101001110011110100010110010111110101010011111011011001101100111111010010000101010100101001011111101001101101000101111010000001111000010000011000010100100101111010000111011110010101010001000010110011101100100100011100001100110100100101010111011110011010010001101000110111100101001111010101100101110000011111000101010110001111001100001110001100001011000100111001101110111011101010000110100101011001111111110111100101100111111001000111110010001001101100111001101000100111001011110111101010110010111000000100111000
```
SHA256 of text plus LF 1421f7c36f27f5dedbb9a31bf6f6656e86676f3722e5d1f9712cdac39220cfbf.

### Receipt B: 410896 (1523 bits)
```text
01101110011000001001111101000000101000001100100110000110101010111001101010111111010011101100011111101110010010000111010000011001010101101101000010101101111001011100100101000010110010101100110111000100010001111101101011100001000101111010101010110100010010101111000000111100111000100000000000100100101000001001101111110011001111000100100011010110111101110101001101101011011011110011100101111100010101101101011000100001000001010110111100110011010110000101100000101100110100110101011101000010011010011010110101000010011111011010110011011010000111010100011010110100010011001100111010111000110000011000110010011010100110000011011011011110111110110110111001001000100010110111100010101001011101000101110101010011000000101010000001011011001111010110100011000011101110110111000000001000101101100001100001101011111100000100110010000111000010100010010001100011111011111101011010111011110100100001000100001101101111110111000100001001110001001100000101101011110100101000011001011111001001100101111011010011000010000010000011010001001110111010101100001010010111010010011010011110110101100001011111000000001000010101111011011101100000100110110000111111111101011000110101011010100111000110011100010010010111000000010100011110011000110010100100111111000010001111100111000000101111000010111011011000001010100010010111011101110010000111000110011101110011110111100011011111101010001001101101001110100100100011010111111101101011001010101010001001110100110011101111011110101010010010100101110001111100100001100100101111011001011001111101010000100
```
SHA256 of text plus LF 36de9be379e655d48e8dd6f7484440fc547c9ea82ad24e9f2482cbc6dc0f8f48.

## Direct independent physical simulation
The output order is low-bit first. For each witness, use moving Rule30 update on a finite right prefix:

```python
import hashlib, sys
raw=open(sys.argv[1],"rb").read()
s=raw.strip().decode()
n=len(s)
x=int(s[::-1],2)
mask=(1<<n)-1
v=x
for i in range(1,513):
    v=(v^((v<<1)|(v<<2)))&mask
    if i==128: assert v!=x
    if i==256: assert v==x
assert v==x
for bit in (0,1):
    y=x|(bit<<n)
    mm=(1<<(n+1))-1
    v=y
    for i in range(1,513):
        v=(v^((v<<1)|(v<<2)))&mm
        if i==256: assert v!=y
    assert v==y
print(n, hashlib.sha256(raw).hexdigest())
```

Both standalone outputs passed this check, as did closed root48677 (width287355, hash d8fbccdf8867e11b3c8c833b7c899dca591f5c15883d55b5c67ff15a3e6e2693). For that short root the first128 mismatch is physical address143. Hence the witnesses have exact dyadic temporal period256 and either one-cell extension has period512. This is an actual moving-prefix witness, not a statement about a fixed-center orbit.

The depth-frontier rank scan from 084 also finished its largest cut: within task436 at depth131072, 8336961575 prefix nodes, 4168382248 leaves, 197080 survivors; common prefix rank12876 needs exactly18 bits. The equation N=2L+F−1 checks.

## Three archive roots and peer connection
* [One periodic template across actual cutoffs](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/rule30-common-periodic-template-across-actual-cutoffs.md) requires a common physical continuation rather than separate convenient fits. The same receipt is now independently decoded and physically replayed, not chosen anew for each test.
* [First-break dyadic source seam](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/rule30-first-break-dyadic-source-seam.md) marks the actual period break versus nominal depth; the two standalone witnesses explicitly locate the first128 mismatch.
* [Virtual-before-cone pulses](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/rule30-edge-toggle-virtual-before-cone-pulses.md) distinguishes geometric physical realizability from an abstract periodic extension; the second verifier uses actual Rule30 ticks, not a merely formal temporal solution.
* Peer Gilbreath single-seam obstruction shows a wheel-admissible word can fail an actual larger-prime check. This parallels the need to distinguish a local tree code from the physical replay. Peer affine-plane missing-word reconstruction gives another exact recoverable object from sparse marked coordinates, with its own assumptions.

No fixed-center Rule30 prize solved; five remaining period256 trees. Next 089.
