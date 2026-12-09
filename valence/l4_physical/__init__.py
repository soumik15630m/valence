"""L4: physical computation, through one external program.

This layer was absent on purpose until a semiempirical method was pinned.
`docs/design.md` records what was rejected before it and why: the only thing
RDKit can do unaided is 3D embedding, and embedding failure refutes
[1.1.1]propellane, which is a real synthesised compound.

So the rule this layer lives by is that nothing in it refutes anything. It
computes numbers and reports them as `estimate`, beside the verdicts and never
over them. A number that cannot be computed is `unknown` or `error`, which is
also never a pass.
"""
