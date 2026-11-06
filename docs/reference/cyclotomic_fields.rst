Cyclotomic Fields
=================

``silex::CyclotomicField`` (``silex/cyclotomic_field.hpp``) is a typed handle
on the field ``Q(zeta_n)`` defined by exactly the cyclotomic polynomial
``Phi_n``.  It holds a ``NumberField``, exposed by ``field()``, which is the
parent of everything built from the handle.  Copying a handle shares the field
data, and two factory calls with the same ``n`` give two distinct parents.

Construction
------------

``CyclotomicField::by_order(n)``
    ``n >= 1``, kept as given (``n = 2 mod 4`` is not reduced).  The defining
    polynomial is ``Phi_n`` and the generator is ``zeta_n``; the field data
    are those of ``NumberField::by_polynomial`` for ``Phi_n``.  ``n = 1`` and
    ``n = 2`` give handles on ``Q``, with ``family()`` generic; ``n = 3, 4, 6``
    give degree two with ``family()`` quadratic.  ``n = 0`` gives an undefined
    handle.

``CyclotomicField::from_field(field)``
    A handle sharing the data of ``field`` when its defining polynomial is
    exactly ``Phi_n``, else undefined.  There is no isomorphism test: a
    different polynomial defining the same field is not recognized.

Accessors
---------

``field()``, ``is_defined()``, ``order()`` (``n``), ``conductor()`` (``n/2``
if ``n = 2 mod 4``, else ``n``), ``degree()`` (``phi(n)``) and
``torsion_order()`` (``lcm(2, n)``).  Each returns ``0`` on an undefined
handle.

``apply_automorphism(out, x, k)`` computes ``sigma_k : zeta_n -> zeta_n^k``
for ``gcd(k, n) = 1``.  Both elements must belong to ``field()``, and ``out``
may alias ``x``.  It returns ``false`` and leaves ``out`` unchanged when
``gcd(k, n) != 1``, the handle is undefined, or an element has another parent.

.. code-block:: cpp

   #include <silex/cyclotomic_field.hpp>

   silex::CyclotomicField Z = silex::CyclotomicField::by_order(12);
   if (!Z.is_defined() || Z.degree() != 4) {
       return false;
   }
