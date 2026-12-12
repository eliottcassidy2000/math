# Proof receipt pilot

A small, opt-in research instrument inspired by Astra's separate [verification recipes](https://github.com/1337isnot1337/solved-conjectures/blob/4480a4d4a64d9e7940429b6200fd5cc80c02d958/docs/verification.md) and [formal scope reports](https://github.com/1337isnot1337/solved-conjectures/blob/4480a4d4a64d9e7940429b6200fd5cc80c02d958/docs/lean-status.md). It complements the [research protocol](../../00-navigation/RESEARCH-PROTOCOL.md), not a new approval process or a reason to re-audit existing canon.

From the checkout, using Node 18 or newer and no packages:

```sh
cd 04-computation/proof-receipt-pilot
node validate-proof-receipt.cjs examples/erdos-592-isolated-shift-cone.json examples/erdos-584-external-pending.json
node validate-proof-receipt.test.cjs
```

The two cards are intentionally unlike: one is a proved restricted result with an open parent target, and one is a source-pinned external claim pending independent review. A receipt binds evidence to both the named claim and exact scope; it also pins the artifact to an owner/repo, path, commit and blob. Set `status` according to the evidence tier:

| Evidence tier | Scoped status |
|---|---|
| `reported` | `candidate` |
| `finite-check` | `finite-only` |
| `written-proof` | `proved-at-scope` |
| `formal-proof` | `proved-at-scope` |

A restricted receipt cannot mark the parent target settled. Finite and formal receipts require a recorded replay with its command and the actual SHA-256 of the preserved output bytes. Use `pending` or `not-applicable` with explicit obligations when there is no replay. The recorded command is data, not something this tool invokes.

The validator checks record structure and internal consistency only. It makes no network requests, does not resolve a pin against GitHub, does not verify the digest against an output file, does not execute upstream code, does not check proofs or Lean axioms, and cannot prevent someone editing all related fields consistently to say something false. Keep review and promotion decisions separate. A single project can issue both a narrow admitted receipt and a broader pending receipt without equating them.
