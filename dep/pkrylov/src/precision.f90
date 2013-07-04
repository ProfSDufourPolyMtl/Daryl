Module PRECISION

  Implicit None
  Integer, Parameter :: pk_wp = Kind( 1.0D+0 )
  Integer, Parameter :: stdin = 5, stdout = 6, stderr = 6

  Real( Kind = pk_wp ), Parameter :: zero = 0.0_pk_wp
  Real( Kind = pk_wp ), Parameter :: one  = 1.0_pk_wp
  Real( Kind = pk_wp ), Parameter :: two  = 2.0_pk_wp
  Real( Kind = pk_wp ), Parameter :: five = 5.0_pk_wp
  Real( Kind = pk_wp ), Parameter :: ten  = 10.0_pk_wp

End Module PRECISION
