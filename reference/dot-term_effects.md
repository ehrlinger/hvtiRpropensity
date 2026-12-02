# The effect each coefficient of a normalized model belongs to

The effect each coefficient of a normalized model belongs to

## Usage

``` r
.term_effects(terms, design_effects, model, family)
```

## Arguments

- terms:

  Coefficient names, as
  [`.model_components()`](https://ehrlinger.github.io/hvtiRpropensity/reference/dot-model_components.md)
  returns them.

- design_effects:

  Output of
  [`.design_effects()`](https://ehrlinger.github.io/hvtiRpropensity/reference/dot-design_effects.md).

- model:

  The fitted model, for a nominal model's response levels.

- family:

  Model family.

## Value

A character vector parallel to `terms`; `NA` for an intercept or an
ordinal threshold, which no effect test includes.
