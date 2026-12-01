# stopf() and warningf() format the message and report the calling function

    Code
      f("a")
    Condition
      Error in `f()`:
      ! `x` must be 1, not a.
    Code
      h("a")
    Condition
      Error in `other()`:
      ! `x` is a.

---

    Code
      g("a")
    Condition
      Warning in `g()`:
      `x` is a.

