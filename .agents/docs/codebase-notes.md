# Codebase notes (Java)

Idioms and constraints in the Java code that aren't obvious from reading one class.


## `InternalWrapper` for ingestion-only mutation

`org.pharmgkb.pharmcat.definition.model.InternalWrapper` is the established way to give `DataManager`
and `Subsetter` access to package-private mutators on `DefinitionFile` and `NamedAllele`. Reach for it
before inventing another access path for something only ingestion needs. Don't widen the mutator's
visibility.


## Gson bypasses constructors

The model classes in `definition.model`, `haplotype` and `haplotype.model` are serialized with Gson.
`DataSerializer.GSON.fromJson()` (and `ResultSerializer.fromJson()`) builds objects **without running
their constructors**. As a result:

- An invariant set up in a constructor (a wrapped collection, a derived field, a cache) does not exist
  on a deserialized instance.
- A cache or unmodifiable view must be built lazily in the getter, not by wrapping the field when the
  object is constructed.
- Tests can use this to build a fixture in a state a constructor wouldn't allow (see
  `.agents/docs/testing.md`).


## Fields that feed `equals()`/`hashCode()`

Several model classes are used as map keys or set members. A setter or a live mutable getter over a
field that feeds `equals()`/`hashCode()`/`compareTo()` can corrupt the containing collection. This was
confirmed with `VariantLocus` in `NamedAllele`'s allele maps. Make such fields immutable, and give the
class a copy constructor for the rare place where a changed value is needed.

When fixing one instance, sweep for the same shape. Verify each hit against real callers before
counting it (see `.agents/docs/investigating.md`).
