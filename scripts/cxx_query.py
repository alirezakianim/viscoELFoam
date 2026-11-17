#!/usr/bin/env python3
"""Semantically exact answers about the solver's C++, via clang AST matchers.

WHAT THIS IS FOR, AND WHEN NOT TO USE IT
----------------------------------------
grep and graphify LOCATE. This RESOLVES. Use it only when a wrong answer would
cost a Colab run, because it costs ~2.5 s and more output than grep:

  * enumerating every consumer of a member before migrating it (S3 spent most
    of a turn doing this by hand);
  * finding every site that WRITES a member -- the query grep is worst at, and
    the one that already cost this project a near-miss: a member mutated
    through a non-const reference parameter (applyAcceptedTransfer) has no `=`
    anywhere near it;
  * deciding which overload a call resolves to.

For a distinctive name like `interfaceDelta_`, `grep -n` is already exact and
costs 0.2 s. Use grep. This is not a replacement for it.

THE TRAP THIS TOOL CARRIES, AND WHY EVERY QUERY IS A UNION
----------------------------------------------------------
The first `writes` matcher written for this file was

    binaryOperator(isAssignmentOperator(), hasLHS(memberExpr(...)))

and it returned **0 matches** on `interfaceDelta_ = deltaTheta_;`, which is two
lines of this solver. OpenFOAM fields assign through an OVERLOADED operator=,
so that is a CXXOperatorCallExpr and not a BinaryOperator at all. A wrong
matcher returns a silent empty result -- exactly the failure mode the project notes
already warn about for graphify, reproduced inside the tool that was meant to
fix it.

So every query here is a UNION over the forms OpenFOAM can express, and
scripts/check_cxx_query.py negative-tests each arm against a known answer.
A `0 matches` from this tool is only evidence if the guard is passing.

THE SECOND MISS (2026-11-16, tooling docket V-06): `writes s18pCount_` printed
`0 matches` while grep finds four writers, and `writes phaseWeights_` found `=`
and missed `phaseWeights_.clear()`. s18pCount_ is `label s18pCount_[2]`: the
writes are `s18pCount_[k] = 0` and `s18pCount_[0] += n`, whose left side is an
element of the member (an arraySubscriptExpr, or an overloaded operator[] on a
List), not the member. The arms above all demanded the bare member. `writes` now
also matches an element assignment / compound assignment (C array or operator[]), and ONE last arm: a
call of a non-const member function on the member (transfer(), ref(),
primitiveFieldRef(), boundaryFieldRef(), correctBoundaryConditions() ...) or of
clear/clearOut/reset/transfer, which tmp<T> declares const though they release
the object. That last arm cannot know whether the function modifies the object, so its sites print with a trailing `?`
("may write"); every other site is a certain write.

Usage:
    scripts/cxx_query.py reads   <member>   [--tu FILE]
    scripts/cxx_query.py writes  <member>   [--tu FILE]
    scripts/cxx_query.py callers <method>   [--tu FILE]
    scripts/cxx_query.py raw     '<matcher>' [--tu FILE]
"""
import argparse, os, re, subprocess, sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
CLANG_QUERY = "/opt/homebrew/opt/llvm/bin/clang-query"
DEFAULT_TU = "user-applications/phaseClotAxisymmetricFluid/phaseClotAxisymmetricFluid.C"

MEMBER = 'memberExpr(member(hasName("%s")))'
MAY = "may:"     # prefix of an arm whose sites are "may write", printed with a trailing ?

def matchers(kind, name):
    """Return the list of matcher strings whose UNION answers `kind`."""
    m = MEMBER % name
    anc = 'hasAncestor(functionDecl().bind("fn"))'
    if kind == "reads":
        # Every appearance of the member, however it is used.
        #
        # THE ANCESTOR CLAUSE GOES INSIDE THE PARENTHESES. The first version of
        # this line emitted `memberExpr(...).bind("use"), hasAncestor(...)`,
        # which is TWO top-level matchers separated by a comma rather than one
        # matcher -- clang-query rejects it and the tool printed `0 matches`
        # for a member with 40 use sites. The tool reproduced, on its own first
        # run, the silent-empty-result failure its header warns about.
        return ['memberExpr(member(hasName("%s")), %s).bind("use")'
                % (name, anc)]
    if kind == "writes":
        return [
            # built-in assignment: scalars, labels, bools
            'binaryOperator(isAssignmentOperator(), hasLHS(ignoringImpCasts('
            '%s.bind("use"))), %s)' % (m, anc),
            # overloaded assignment: every OpenFOAM field type
            'cxxOperatorCallExpr(hasOverloadedOperatorName("="), '
            'hasArgument(0, ignoringImpCasts(%s.bind("use"))), %s)' % (m, anc),
            # mutated through a non-const reference parameter -- no `=` in sight
            'callExpr(forEachArgumentWithParam(ignoringImpCasts(%s.bind("use")),'
            ' parmVarDecl(hasType(referenceType(pointee(unless('
            'isConstQualified())))))), %s)' % (m, anc),
            # compound assignment through an overload (`++`/`--` are not covered)
            'cxxOperatorCallExpr(hasAnyOverloadedOperatorName("+=","-=","*=","/="),'
            ' hasArgument(0, ignoringImpCasts(%s.bind("use"))), %s)' % (m, anc),
            # an ELEMENT of the member assigned: a C array (`a[k] = 0`, `a[0] += n`)
            'binaryOperator(isAssignmentOperator(), hasLHS(ignoringImpCasts('
            'arraySubscriptExpr(hasBase(ignoringImpCasts(%s.bind("use")))))), %s)'
            % (m, anc),
            # ... a List/Field element of a built-in type through operator[]
            # (`thetaC_[celli] = 0.0`: a BinaryOperator whose left side is the
            # operator[] CALL, so neither arm above nor the overloaded `=` sees it)
            'binaryOperator(isAssignmentOperator(), hasLHS(ignoringImpCasts('
            'cxxOperatorCallExpr(hasOverloadedOperatorName("[]"), '
            'hasArgument(0, ignoringImpCasts(%s.bind("use")))))), %s)' % (m, anc),
            # ... and a class-type element (`thetaPendingB_[celli] = Zero`)
            'cxxOperatorCallExpr(hasAnyOverloadedOperatorName("=","+=","-=","*=","/="),'
            ' hasArgument(0, ignoringImpCasts(cxxOperatorCallExpr('
            'hasOverloadedOperatorName("[]"), hasArgument(0, ignoringImpCasts('
            '%s.bind("use")))))), %s)' % (m, anc),
            # LAST, and the only "may write" arm: a non-const member function
            # called on the member (transfer, ref, primitiveFieldRef,
            # correctBoundaryConditions ...), or one of the names that release
            # or replace the object although OpenFOAM declares them const:
            # tmp<T>::clear() is `inline void clear() const` (tmp.H:154), and
            # phaseWeights_.clear() is such a write.
            MAY + 'cxxMemberCallExpr(on(ignoringImpCasts(%s.bind("use"))), '
            'callee(cxxMethodDecl(anyOf(unless(isConst()), hasAnyName('
            '"clear", "clearOut", "reset", "transfer")))), %s)' % (m, anc),
        ]
    if kind == "callers":
        # Same parenthesis rule as reads above.
        return [
            'callExpr(callee(functionDecl(hasName("%s"))), %s).bind("use")'
            % (name, anc),
            'cxxMemberCallExpr(callee(cxxMethodDecl(hasName("%s"))), %s)'
            '.bind("use")' % (name, anc),
        ]
    raise SystemExit("unknown query kind %r" % kind)


def run(matcher, tu):
    script = "set bind-root false\nm %s\n" % matcher
    p = subprocess.run([CLANG_QUERY, "-p", ROOT, tu],
                       input=script, capture_output=True, text=True, cwd=ROOT)
    return p.stdout + p.stderr


LOC = re.compile(r'^(?P<f>.+?):(?P<line>\d+):(?P<col>\d+): note: "(?P<b>\w+)" binds here')

def parse(out):
    """-> list of (fn_line, use_line). clang-query emits fn then use, paired."""
    pairs, pending = [], None
    for ln in out.split("\n"):
        m = LOC.match(ln)
        if not m:
            continue
        if m.group("b") == "fn":
            pending = int(m.group("line"))
        elif m.group("b") == "use":
            pairs.append((pending, int(m.group("line"))))
            pending = None
    return pairs


# `(` may sit on the NEXT line -- this codebase writes long signatures as
#     void Foam::solvers::phaseClotAxisymmetricFluid::writePlateletOperatorAudit
#     (
# and a regex demanding `::name(` on one line fell back to "line 9076" for two
# of the five functions in the first run of this tool.
NAME = re.compile(r"::(\w+)\s*(?:\(|$)")

def fn_name(src_lines, decl_line):
    """Cosmetic only. The LINE NUMBER is the authoritative answer."""
    if decl_line is None:
        return "<file scope>"
    for i in range(decl_line - 1, min(decl_line + 6, len(src_lines))):
        m = NAME.search(src_lines[i])
        if m:
            return m.group(1)
    return "line %d" % decl_line


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("kind", choices=["reads", "writes", "callers", "raw"])
    ap.add_argument("name")
    ap.add_argument("--tu", default=DEFAULT_TU)
    a = ap.parse_args()

    if not os.path.exists(os.path.join(ROOT, "compile_commands.json")):
        sys.exit("no compile_commands.json -- run scripts/gen_compile_commands.py")

    ms = [a.name] if a.kind == "raw" else matchers(a.kind, a.name)
    src = open(os.path.join(ROOT, a.tu)).read().split("\n")

    seen, per_fn, may = set(), {}, set()
    for m in ms:
        is_may = m.startswith(MAY)
        for decl, use in parse(run(m[len(MAY):] if is_may else m, a.tu)):
            if use in seen:
                continue
            seen.add(use)
            if is_may:
                may.add(use)
            per_fn.setdefault(fn_name(src, decl), []).append(use)

    if not per_fn:
        print("0 matches. A zero here is evidence ONLY if "
              "scripts/check_cxx_query.py passes -- see the header of this file.")
        return
    width = max(len(k) for k in per_fn)
    for fn in sorted(per_fn, key=lambda k: min(per_fn[k])):
        print("%-*s  %s" % (width, fn, ", ".join(
            str(x) + ("?" if x in may else "") for x in sorted(per_fn[fn]))))
    print("-- %d site(s) in %d function(s), union of %d matcher(s)"
          % (len(seen), len(per_fn), len(ms)))
    if may:
        print("-- %d of them marked ? : a call of a member function that may "
              "modify the member (non-const, or clear/reset/...); read the line" % len(may))


if __name__ == "__main__":
    main()
