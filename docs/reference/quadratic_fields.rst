Quadratic Fields
================

``silex::QuadraticField`` (``silex/quadratic_field.hpp``) is a typed handle on
a quadratic number field.  It holds a ``NumberField``, exposed by ``field()``,
which is the parent of everything built from the handle; algorithms keep
taking ``const NumberField&``.  Copying a handle shares the field data, as
copying a ``NumberField`` does, and two factory calls with the same input give
two distinct parents.

Construction
------------

``QuadraticField::by_radicand(d)``
    ``d`` squarefree, ``d != 0, 1``.  The defining polynomial is ``x^2 - d``
    and the generator is ``sqrt(d)``; the field data are those of
    ``NumberField::quadratic(d)``.

``QuadraticField::by_discriminant(D)``
    ``D`` a fundamental discriminant other than ``1``.  The defining
    polynomial is ``x^2 - x + (1 - D)/4`` when ``D = 1 mod 4`` and
    ``x^2 - D/4`` otherwise (the ``quadpoly(D)`` convention of GP), so the
    equation order is the maximal order.  The field data are those of
    ``NumberField::by_polynomial`` for that polynomial.

``QuadraticField::from_field(field)``
    A handle sharing the data of ``field`` when ``field.family()`` is
    ``NumberFieldFamily::quadratic``, so every monic integral quadratic
    defining polynomial qualifies.

Each factory returns an undefined handle on invalid input.

Accessors
---------

``field()``, ``is_defined()``, ``radicand(out)`` (the squarefree ``d``),
``discriminant(out)`` (the fundamental discriminant ``D``) and
``is_imaginary()`` (``D < 0``).  ``generator_in_radicand(u, v, w)`` writes
integers with ``generator = (u + v sqrt(d)) / w``, ``w > 0``, ``v > 0`` and
``gcd(u, v, w) = 1``, where ``sqrt(d)`` is the element
``(w * generator - u) / v`` of ``field()``.  On an undefined handle the
accessors write ``0`` or return ``false``, and ``field()`` is an undefined
``NumberField``.

``NumberField::backend_kind()``, ``NumberField::quadratic_radicand`` and
``Order::quadratic_conductor`` keep their meaning: they report the quadratic
backend only for the generator shape ``x^2 - d``.  A field defined by
``x^2 - x + c`` therefore has ``family() == quadratic`` while its
``backend_kind()`` stays generic; read its radicand with
``QuadraticField::radicand``.

The quadratic element formulas follow the family, not the backend kind:
on every field with ``family() == quadratic``, ``Element::trace``,
``Element::norm``, ``Element::conjugate`` and ``Element::is_square`` write
the element as ``p + q sqrt(d)`` through the generator above (an exact
change of basis) and use ``Tr = 2 p``, ``N = p^2 - d q^2``, the conjugate
``p - q sqrt(d)`` and the quadratic square root, whose result is checked
by squaring.  ``Element::conjugate`` therefore succeeds on a field defined
by ``x^2 - x + c`` as on one defined by ``x^2 - d``.

.. code-block:: cpp

   #include <silex/flint/fmpz.hpp>
   #include <silex/quadratic_field.hpp>

   silex::flint::Fmpz D;
   silex::flint::fmpz_set_si(silex::flint::FmpzRef(D), -3);

   silex::QuadraticField Q =
           silex::QuadraticField::by_discriminant(silex::flint::FmpzConstRef(D));
   if (!Q.is_defined()) {
       return false;
   }
