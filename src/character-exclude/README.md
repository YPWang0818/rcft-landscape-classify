# character-exclude (scan mode)

The exclusion tests of every vector, in order, each with an exact certificate: modularity, Lemma G, gluing (with
the catalogue partners at c + c̃ = 24, and with itself at c = 12), the current-algebra tests, the Lagrangian-algebra
test and the second-moment LP. A vector that no test excludes is consistent. Runs after `mlde-extensions`. The tests
are described in Part I, Sec. 2.7.

    character-exclude --db db/bootstrap_data.db --defaults src/character-exclude/defaults.yaml [--owner NAME] [--once]

`voa-admin exclude vectors` runs the tests on a list of vectors.
