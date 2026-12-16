
subroutine grid(node_xy,nelemx,nelemy,node_num)

  implicit none

 
  integer ( kind = 4 ) nelemx 
  integer ( kind = 4 ) nelemy 
  integer ( kind = 4 ) col
  integer ( kind = 4 ) node
  integer ( kind = 4 ) node_num
  real    ( kind = 8 ),   dimension ( 3, node_num ) :: node_xy

  integer ( kind = 4 ) row


!  Generate the coordinates of the nodes.
!
 node = 0
 do row = 0, nelemy
   do col = 0, nelemx
      node = node + 1
      node_xy(1,node) = -.50d+00+real(col,kind=8)*(1.0d+00/real(nelemx, kind=8)) 
      node_xy(2,node) = -.50d+00+real(row,kind=8)*(1.0d+00/real(nelemy, kind=8)) 
      node_xy(3,node) = 0.0d+00
   end do
 end do

 return
end subroutine grid

subroutine grid_t3_element_num ( nelemx, nelemy, element_num )

!*****************************************************************************80
!
!! GRID_T3_ELEMENT_NUM counts the elements in a grid of 3 node triangles.
!
!  Example:
!
!    Input:
!
!      NELEMX = 3, NELEMY = 2
!
!    Output:
!
!      ELEMENT_NUM = 2 * NELEMX * NELEMY = 12
!
!  Licensing:
!
!    This code is distributed under the GNU LGPL license.
!
!  Modified:
!
!    14 April 2005
!
!  Author:
!
!    John Burkardt
!
!  Parameters:
!
!    Input, integer ( kind = 4 ) NELEMX, NELEMY, the number of elements along the
!    X and Y directions.  The number of elements generated will be
!    NELEMX * NELEMY.
!
!    Output, integer ( kind = 4 ) ELEMENT_NUM, the number of elements in the grid.
!
  implicit none

  integer ( kind = 4 ) element_num
  integer ( kind = 4 ) nelemx
  integer ( kind = 4 ) nelemy

  element_num = 2 * nelemx * nelemy

  return
end subroutine grid_t3_element_num

subroutine grid_t3_node_num ( nelemx, nelemy, node_num )

!*****************************************************************************80
!
!! GRID_T3_NODE_NUM counts the nodes in a grid of 3 node triangles.
!
!  Licensing:
!
!    This code is distributed under the GNU LGPL license.
!
!  Modified:
!
!    05 October 2005
!
!  Author:
!
!    John Burkardt
!
!  Parameters:
!
!    Input, integer ( kind = 4 ) NELEMX, NELEMY, the number of elements along the
!    X and Y directions.  The number of elements generated will be
!    NELEMX * NELEMY.
!
!    Output, integer ( kind = 4 ) NODE_NUM, the number of nodes in the grid.
!
  implicit none

  integer ( kind = 4 ) nelemx
  integer ( kind = 4 ) nelemy
  integer ( kind = 4 ) node_num

  node_num = ( nelemx + 1 ) * ( nelemy + 1 )

  return
end subroutine grid_t3_node_num

subroutine grid_t3_element ( nelemx, nelemy, element_node )

!*****************************************************************************80
!
!! GRID_T3_ELEMENT produces an element grid of pairs of 3 node triangles.
!
!  Example:
!
!    Input:
!
!      NELEMX = 3, NELEMY = 2
!
!    Output:
!
!      ELEMENT_NODE = 
!         1,  2,  5;
!         6,  5,  2;
!         2,  3,  6;
!         7,  6,  3;
!         3,  4,  7;
!         8,  7,  4;
!         5,  6,  9;
!        10,  9,  6;
!         6,  7, 10;
!        11, 10,  7;
!         7,  8, 11;
!        12, 11,  8.
!
!  Grid:
!
!    9---10---11---12
!    |\ 8 |\10 |\12 |
!    | \  | \  | \  |
!    |  \ |  \ |  \ |
!    |  7\|  9\| 11\|
!    5----6----7----8
!    |\ 2 |\ 4 |\ 6 |
!    | \  | \  | \  |
!    |  \ |  \ |  \ |
!    |  1\|  3\|  5\|
!    1----2----3----4
!
!  Reference Element T3:
!
!    |
!    1  3
!    |  |\
!    |  | \
!    S  |  \
!    |  |   \
!    |  |    \
!    0  1-----2
!    |
!    +--0--R--1-->
!
!  Licensing:
!
!    This code is distributed under the GNU LGPL license.
!
!  Modified:
!
!    07 April 2004
!
!  Author:
!
!    John Burkardt
!
!  Parameters:
!
!    Input, integer ( kind = 4 ) NELEMX, NELEMY, the number of elements along the
!    X and Y directions.  The number of elements generated will be
!    2 * NELEMX * NELEMY.
!
!    Output, integer ( kind = 4 ) ELEMENT_NODE(3,2*NELEMX*NELEMY), the nodes that form
!    each element.
!
  implicit none

  integer ( kind = 4 ) nelemx
  integer ( kind = 4 ) nelemy
  integer ( kind = 4 ), parameter :: element_order = 3

  integer ( kind = 4 ) element
  integer ( kind = 4 ) element_node(element_order,2*nelemx*nelemy)
  integer ( kind = 4 ) i
  integer ( kind = 4 ) j
  integer ( kind = 4 ) ne
  integer ( kind = 4 ) nw
  integer ( kind = 4 ) se
  integer ( kind = 4 ) sw
!
!  Node labeling:
!
!    NW--NE
!     |\ |
!     | \|
!    SW--SE
!
  element = 0
 
  do j = 1, nelemy
    do i = 1, nelemx

      sw = i     + ( j - 1 ) * ( nelemx + 1 )
      se = i + 1 + ( j - 1 ) * ( nelemx + 1 )
      nw = i     +   j       * ( nelemx + 1 )
      ne = i + 1 +   j       * ( nelemx + 1 )

      element = element + 1

      element_node(1,element) = sw
      element_node(2,element) = se
      element_node(3,element) = nw

      element = element + 1

      element_node(1,element) = ne
      element_node(2,element) = nw
      element_node(3,element) = se

    end do
  end do

  return
end subroutine grid_t3_element

subroutine sphere_grid_t3_element ( nelemx, nelemy, element_node )

!*****************************************************************************80
!
!! SPHERE_GRID_T3_ELEMENT produces a T3 sphere grid.
!
!  Discussion:
!
!    This would be the same as the grid in a plane, except that all the
!    nodes along the bottom edge are identified (replaced by a single node
!    that is the south pole) and similarly for the top edge, and the
!    nodes on the extreme right edge are identified pairwise with those 
!    on the extreme left edge.
!
!  Example:
!
!    Input:
!
!      NELEMX = 3, NELEMY = 4
!
!    Output:
!
!      ELEMENT_NODE =
!         1,  3,  2;
!         1,  4,  3;
!         1,  2,  4;
!         2,  3,  5
!         6,  5,  3
!         3,  4,  6
!         7,  6,  4;
!         4,  2,  7;
!         5,  7,  2;
!         5,  6,  8;
!         9,  8,  6;
!         6,  7,  9;
!        10,  9,  7;
!         7,  5, 10;
!         8, 10,  5;
!         8,  9, 11;
!         9, 10, 11;
!        10,  8, 11;
!
!  Grid:
!
!   11    11    11    11
!    | \   | \   | \   |
!    |  \  |  \  |  \  |
!    |E16\ |E17 \|E18\ |
!    8-----9----10-----8
!    | \E11| \E13| \E15|
!    |  \  |  \  |  \  |
!    |E10\ |E12\ |E14\ |
!    5-----6-----7-----5
!    | \E5 | \E7 | \E9 |
!    |  \  |  \  |  \  |
!    |E4 \ |E6 \ |E8 \ |
!    2-----3-----4-----2
!      \E1 | \E2 | \E3 |
!       \  |  \  |  \  |
!        \ |   \ |   \ |
!          1     1     1
!
!  Reference Element T3:
!
!    |
!    1  3
!    |  |\
!    |  | \
!    S  |  \
!    |  |   \
!    |  |    \
!    0  1-----2
!    |
!    +--0--R--1-->
!
!  Modified:
!
!    14 June 2006
!
!  Author:
!
!    John Burkardt
!
!  Parameters:
!
!    Input, integer ( kind = 4 ) NELEMX, NELEMY, the number of elements along the
!    X and Y directions.
!
!    Output, integer ( kind = 4 ) ELEMENT_NODE(3,2*NELEMX*(NELEMY-1)), the nodes that form
!    each element.
!
  implicit none

  integer ( kind = 4 ) nelemx
  integer ( kind = 4 ) nelemy
  integer ( kind = 4 ), parameter :: element_order = 3

  integer ( kind = 4 ) base1
  integer ( kind = 4 ) base2
  integer ( kind = 4 ) element
  integer ( kind = 4 ) element_node(element_order,2*nelemx*(nelemy-1))
  integer ( kind = 4 ) i
  integer ( kind = 4 ) j
  integer ( kind = 4 ) ne
  integer ( kind = 4 ) nw
  integer ( kind = 4 ) se
  integer ( kind = 4 ) sw

  element = 0

  do j = 1, nelemy

    base1 = ( j - 1 ) * nelemx + 2 - nelemx

    do i = 1, nelemx

      base2 = base1 + i - 1

      sw = base2
      if ( i < nelemx ) then
        se = base2 + 1
      else
        se = base1
      end if
      nw = sw + nelemx
      ne = se + nelemx

      if ( j == 1 ) then
        sw = 1
        se = 1
      else if ( j == nelemy ) then
        nw = base1 + nelemx
        ne = base1 + nelemx
      end if

      if ( 1 < j ) then
        element = element + 1
        element_node(1,element) = sw
        element_node(2,element) = se
        element_node(3,element) = nw
      end if

      if ( j < nelemy ) then
        element = element + 1
        element_node(1,element) = ne
        element_node(2,element) = nw
        element_node(3,element) = se
      end if

    end do
  end do

  return
end
subroutine sphere_grid_t3_element_num ( nelemx, nelemy, element_num )

!*****************************************************************************80
!
!! SPHERE_GRID_T3_ELEMENT_NUM counts the elements in a T3 sphere grid.
!
!  Example:
!
!    Input:
!
!      NELEMX = 6, NELEMY = 4
!
!    Output:
!
!      ELEMENT_NUM = 2 * NELEMX * ( NELEMY - 1 ) = 36
!
!  Modified:
!
!    14 June 2006
!
!  Author:
!
!    John Burkardt
!
!  Parameters:
!
!    Input, integer ( kind = 4 ) NELEMX, NELEMY, the number of elements along the
!    X and Y directions. 
!
!    Output, integer ( kind = 4 ) ELEMENT_NUM, the number of elements in the grid.
!
  implicit none

  integer ( kind = 4 ) element_num
  integer ( kind = 4 ) nelemx
  integer ( kind = 4 ) nelemy

  element_num = 2 * nelemx * ( nelemy - 1 )

  return
end
subroutine sphere_grid_t3_node_num ( nelemx, nelemy, node_num )

!*****************************************************************************80
!
!! SPHERE_GRID_T3_NODE_NUM counts nodes in a T3 sphere grid.
!
!  Modified:
!
!    14 June 2006
!
!  Author:
!
!    John Burkardt
!
!  Parameters:
!
!    Input, integer ( kind = 4 ) NELEMX, NELEMY, the number of elements along the
!    X and Y directions.
!
!    Output, integer ( kind = 4 ) NODE_NUM, the number of nodes in the grid.
!
  implicit none

  integer ( kind = 4 ) nelemx
  integer ( kind = 4 ) nelemy
  integer ( kind = 4 ) node_num

  node_num = nelemx * ( nelemy - 1 ) + 2

  return
end
subroutine sphere_grid_t3_node_xyz ( nelemx, nelemy, node_xyz )

!*****************************************************************************80
!
!! SPHERE_GRID_T3_NODE_XYZ produces node coordinates for a T3 sphere grid.
!
!  Discussion:
!
!    The number of nodes to be generated is
!
!      NODE_NUM = NELEMX * ( NELEMY - 1 ) + 2
!
!  Modified:
!
!    14 June 2006
!
!  Author:
!
!    John Burkardt
!
!  Parameters:
!
!    Input, integer ( kind = 4 ) NELEMX, NELEMY, the number of elements along the
!    X and Y directions. 
!
!    Output, real ( kind = 8 ) NODE_XYZ(3,NODE_NUM), 
!    the node coordinates.
!
  implicit none

  integer ( kind = 4 ) nelemx
  integer ( kind = 4 ) nelemy

  integer ( kind = 4 ) i
  integer ( kind = 4 ) j
  integer ( kind = 4 ) node
  real    ( kind = 8 ) node_xyz(3,nelemx*(nelemy-1)+2)
  real    ( kind = 8 ) phi
  real    ( kind = 8 ), parameter :: pi = 3.141592653589793D+00
  real    ( kind = 8 ) theta

  node = 0

  node = node + 1      
  node_xyz(1,node) =  0.0D+00
  node_xyz(2,node) =  0.0D+00
  node_xyz(3,node) = -1.0D+00

  do j = nelemy, 2, -1

    phi = real ( j - 1, kind = 8 ) * pi &
        / real ( nelemy, kind = 8 )

    do i = 1, nelemx

      theta = real ( i - 1, kind = 8 ) * 2.0D+00 * pi &
            / real ( nelemx, kind = 8 )

      node = node + 1      
      node_xyz(1,node) = cos ( theta ) * sin ( phi )
      node_xyz(2,node) = sin ( theta ) * sin ( phi )
      node_xyz(3,node) =                 cos ( phi )

    end do
  end do

  node = node + 1      
  node_xyz(1,node) =  0.0D+00
  node_xyz(2,node) =  0.0D+00
  node_xyz(3,node) =  1.0D+00

  return
end






subroutine triangulation_order3_neighbor_triangles ( triangle_num, tri_vert, &
  tri_nabe,row )

!*****************************************************************************80
!
!! TRIANGULATION_ORDER3_NEIGHBOR_TRIANGLES determines triangle neighbors.
!
!  Discussion:
!
!    A triangulation of a set of nodes can be completely described by
!    the coordinates of the nodes, and the list of nodes that make up
!    each triangle.  However, in some cases, it is necessary to know
!    triangle adjacency information, that is, which triangle, if any,
!    is adjacent to a given triangle on a particular side.
!
!    This routine creates a data structure recording this information.
!
!    The primary amount of work occurs in sorting a list of 3 * TRIANGLE_NUM
!    data items.
!
!  Example:
!
!    The input information from TRI_VERT:
!
!    Triangle   Nodes
!    --------   ---------------
!     1         3      4      1
!     2         3      1      2
!     3         3      2      8
!     4         2      1      5
!     5         8      2     13
!     6         8     13      9
!     7         3      8      9
!     8        13      2      5
!     9         9     13      7
!    10         7     13      5
!    11         6      7      5
!    12         9      7      6
!    13        10      9      6
!    14         6      5     12
!    15        11      6     12
!    16        10      6     11
!
!    The output information in TRI_NABE:
!
!    Triangle  Neighboring Triangles
!    --------  ---------------------
!
!     1        -1     -1      2
!     2         1      4      3
!     3         2      5      7
!     4         2     -1      8
!     5         3      8      6
!     6         5      9      7
!     7         3      6     -1
!     8         5      4     10
!     9         6     10     12
!    10         9      8     11
!    11        12     10     14
!    12         9     11     13
!    13        -1     12     16
!    14        11     -1     15
!    15        16     14     -1
!    16        13     15     -1
!
!  Licensing:
!
!    This code is distributed under the GNU LGPL license. 
!
!  Modified:
!
!    17 July 2001
!
!  Author:
!
!    John Burkardt
!
!  Parameters:
!
!    Input, integer ( kind = 4 ) TRIANGLE_NUM, the number of triangles.
!
!    Input, integer ( kind = 4 ) TRI_VERT(3,TRIANGLE_NUM), the nodes that make up each triangle.
!
!    Output, integer ( kind = 4 ) TRI_NABE(3,TRIANGLE_NUM), the three triangles that are direct
!    neighbors of a given triangle.  TRI_NABE(1,I) is the index of the triangle
!    which touches side 1, defined by nodes 2 and 3, and so on.  TRI_NABE(1,I)
!    is negative if there is no neighbor on that side.  In this case, that
!    side of the triangle lies on the boundary of the triangulation.
!
  implicit none

  integer ( kind = 4 ) triangle_num
  
 
  integer ( kind = 4 ) i
  integer ( kind = 4 ) irow
  integer ( kind = 4 ) j
  integer ( kind = 4 ) k
  integer ( kind = 4 ) row(3*triangle_num,4)
  integer ( kind = 4 ) side1
  integer ( kind = 4 ) side2
  integer ( kind = 4 ) tri_nabe(3,triangle_num)
  integer ( kind = 4 ) tri
  integer ( kind = 4 ) tri_vert(3,triangle_num)
  integer ( kind = 4 ) tri1
  integer ( kind = 4 ) tri2
!
!  Step 1.
!  From the list of nodes for triangle T, of the form: (I,J,K)
!  construct the three neighbor relations:
!
!    (I,J,1,T) or (J,I,1,T),
!    (J,K,2,T) or (K,J,2,T),
!    (K,I,3,T) or (I,K,3,T)
!
!  where we choose (I,J,1,T) if I < J, or else (J,I,1,T)
!
 
 do tri = 1, triangle_num

    i = tri_vert(1,tri)
    j = tri_vert(2,tri)
    k = tri_vert(3,tri)

    if ( i < j ) then
      row(3*(tri-1)+1,1:4) = (/ i, j, 1, tri /)
    else
      row(3*(tri-1)+1,1:4) = (/ j, i, 1, tri /)
    end if

   ! write(*,*)row(3*(tri-1)+1,:)

    if ( j < k ) then
      row(3*(tri-1)+2,1:4) = (/ j, k, 2, tri /)
    else
      row(3*(tri-1)+2,1:4) = (/ k, j, 2, tri /)
    end if
   ! write(*,*)row(3*(tri-1)+2,:)

    if ( k < i ) then
      row(3*(tri-1)+3,1:4) = (/ k, i, 3, tri /)
    else
      row(3*(tri-1)+3,1:4) = (/ i, k, 3, tri /)
    end if
  !  write(*,*)row(3*(tri-1)+3,:)
  end do
!
!  Step 2. Perform an ascending dictionary sort on the neighbor relations.
!  We only intend to sort on columns 1 and 2; the routine we call here
!  sorts on columns 1 through 4 but that won't hurt us.
!
!  What we need is to find cases where two triangles share an edge.
!  Say they share an edge defined by the nodes I and J.  Then there are
!  two rows of ROW that start out ( I, J, ?, ? ).  By sorting ROW,
!  we make sure that these two rows occur consecutively.  That will
!  make it easy to notice that the triangles are neighbors.
!
  call i4row_sort_a ( 3*triangle_num, 4, row )
 

!
!  Step 3. Neighboring triangles show up as consecutive rows with
!  identical first two entries.  Whenever you spot this happening,
!  make the appropriate entries in TRI_NABE.
!
  tri_nabe(1:3,1:triangle_num) = -1

  irow = 1

  do

    if ( 3 * triangle_num <= irow ) then
      exit
    end if

    if ( row(irow,1) /= row(irow+1,1) .or. row(irow,2) /= row(irow+1,2) ) then
      irow = irow + 1
      cycle
    end if

    side1 = row(irow,3)
    tri1 = row(irow,4)
    side2 = row(irow+1,3)
    tri2 = row(irow+1,4)

    tri_nabe(side1,tri1) = tri2
    tri_nabe(side2,tri2) = tri1

    irow = irow + 2

  end do

  return
end subroutine triangulation_order3_neighbor_triangles

subroutine i4row_sort_a ( m, n, a )

!*****************************************************************************80
!
!! I4ROW_SORT_A ascending sorts the rows of an I4ROW.
!
!  Discussion:
!
!    In lexicographic order, the statement "X < Y", applied to two
!    vectors X and Y of length M, means that there is some index I, with
!    1 <= I <= M, with the property that
!
!      X(J) = Y(J) for J < I,
!    and
!      X(I) < Y(I).
!
!    In other words, X is less than Y if, at the first index where they
!    differ, the X value is less than the Y value.
!
!  Example:
!
!    Input:
!
!      M = 5, N = 3
!
!      A =
!        3  2  1
!        2  4  3
!        3  1  8
!        2  4  2
!        1  9  9
!
!    Output:
!
!      A =
!        1  9  9
!        2  4  2
!        2  4  3
!        3  1  8
!        3  2  1
!
!  Licensing:
!
!    This code is distributed under the GNU LGPL license. 
!
!  Modified:
!
!    25 September 2001
!
!  Author:
!
!    John Burkardt
!
!  Parameters:
!
!    Input, integer ( kind = 4 ) M, the number of rows of A.
!
!    Input, integer ( kind = 4 ) N, the number of columns of A.
!
!    Input/output, integer ( kind = 4 ) A(M,N).
!    On input, the array of M rows of N-vectors.
!    On output, the rows of A have been sorted in ascending
!    lexicographic order.
!
  implicit none

  integer ( kind = 4 ) m
  integer ( kind = 4 ) n

  integer ( kind = 4 ) a(m,n)
  integer ( kind = 4 ) i
  integer ( kind = 4 ) indx
  integer ( kind = 4 ) isgn
  integer ( kind = 4 ) j

  if ( m <= 1 ) then
    return
  end if

  if ( n <= 0 ) then
    return
  end if
!
!  Initialize.
!
  i = 0
  indx = 0
  isgn = 0
  j = 0
!
!  Call the external heap sorter.
!
  do

    call sort_heap_external ( m, indx, i, j, isgn )
!
!  Interchange the I and J objects.
!
    if ( 0 < indx ) then

      call i4row_swap ( m, n, a, i, j )
!
!  Compare the I and J objects.
!
    else if ( indx < 0 ) then

      call i4row_compare ( m, n, a, i, j, isgn )

    else if ( indx == 0 ) then

      exit

    end if

  end do

  return
end subroutine i4row_sort_a

subroutine sort_heap_external ( n, indx, i, j, isgn )

!*****************************************************************************80
!
!! SORT_HEAP_EXTERNAL externally sorts a list of items into ascending order.
!
!  Discussion:
!
!    The actual list of data is not passed to the routine.  Hence this
!    routine may be used to sort integer ( kind = 4 )s, reals, numbers, names,
!    dates, shoe sizes, and so on.  After each call, the routine asks
!    the user to compare or interchange two items, until a special
!    return value signals that the sorting is completed.
!
!  Licensing:
!
!    This code is distributed under the GNU LGPL license. 
!
!  Modified:
!
!    05 February 2004
!
!  Author:
!
!    FORTRAN77 original version by Albert Nijenhuis, Herbert Wilf.
!    FORTRAN90 version by John Burkardt
!
!  Reference:
!
!    Albert Nijenhuis and Herbert Wilf,
!    Combinatorial Algorithms,
!    Academic Press, 1978, second edition,
!    ISBN 0-12-519260-6.
!
!  Parameters:
!
!    Input, integer ( kind = 4 ) N, the number of items to be sorted.
!
!    Input/output, integer ( kind = 4 ) INDX, the main communication signal.
!
!    The user must set INDX to 0 before the first call.
!    Thereafter, the user should not change the value of INDX until
!    the sorting is done.
!
!    On return, if INDX is
!
!      greater than 0,
!      * interchange items I and J;
!      * call again.
!
!      less than 0,
!      * compare items I and J;
!      * set ISGN = -1 if I < J, ISGN = +1 if J < I;
!      * call again.
!
!      equal to 0, the sorting is done.
!
!    Output, integer ( kind = 4 ) I, J, the indices of two items.
!    On return with INDX positive, elements I and J should be interchanged.
!    On return with INDX negative, elements I and J should be compared, and
!    the result reported in ISGN on the next call.
!
!    Input, integer ( kind = 4 ) ISGN, results of comparison of elements I and J.
!    (Used only when the previous call returned INDX less than 0).
!    ISGN <= 0 means I is less than or equal to J;
!    0 <= ISGN means I is greater than or equal to J.
!
  implicit none

  integer ( kind = 4 ) i
  integer ( kind = 4 ), save :: i_save = 0
  integer ( kind = 4 ) indx
  integer ( kind = 4 ) isgn
  integer ( kind = 4 ) j
  integer ( kind = 4 ), save :: j_save = 0
  integer ( kind = 4 ), save :: k = 0
  integer ( kind = 4 ), save :: k1 = 0
  integer ( kind = 4 ) n
  integer ( kind = 4 ), save :: n1 = 0
!
!  INDX = 0: This is the first call.
!
  if ( indx == 0 ) then

    i_save = 0
    j_save = 0
    k = n / 2
    k1 = k
    n1 = n
!
!  INDX < 0: The user is returning the results of a comparison.
!
  else if ( indx < 0 ) then

    if ( indx == -2 ) then

      if ( isgn < 0 ) then
        i_save = i_save + 1
      end if

      j_save = k1
      k1 = i_save
      indx = -1
      i = i_save
      j = j_save
      return

    end if

    if ( 0 < isgn ) then
      indx = 2
      i = i_save
      j = j_save
      return
    end if

    if ( k <= 1 ) then

      if ( n1 == 1 ) then
        i_save = 0
        j_save = 0
        indx = 0
      else
        i_save = n1
        n1 = n1 - 1
        j_save = 1
        indx = 1
      end if

      i = i_save
      j = j_save
      return

    end if

    k = k - 1
    k1 = k
!
!  0 < INDX, the user was asked to make an interchange.
!
  else if ( indx == 1 ) then

    k1 = k

  end if

  do

    i_save = 2 * k1

    if ( i_save == n1 ) then
      j_save = k1
      k1 = i_save
      indx = -1
      i = i_save
      j = j_save
      return
    else if ( i_save <= n1 ) then
      j_save = i_save + 1
      indx = -2
      i = i_save
      j = j_save
      return
    end if

    if ( k <= 1 ) then
      exit
    end if

    k = k - 1
    k1 = k

  end do

  if ( n1 == 1 ) then
    i_save = 0
    j_save = 0
    indx = 0
    i = i_save
    j = j_save
  else
    i_save = n1
    n1 = n1 - 1
    j_save = 1
    indx = 1
    i = i_save
    j = j_save
  end if

  return
end subroutine sort_heap_external

subroutine i4row_swap ( m, n, a, irow1, irow2 )

!*****************************************************************************80
!
!! I4ROW_SWAP swaps two rows of an I4ROW.
!
!  Modified:
!
!    04 April 2001
!
!  Author:
!
!    John Burkardt
!
!  Parameters:
!
!    Input, integer ( kind = 4 ) M, N, the number of rows and columns.
!
!    Input/output, integer ( kind = 4 ) A(M,N), an array of data.
!
!    Input, integer ( kind = 4 ) IROW1, IROW2, the two rows to swap.
!
  implicit none

  integer ( kind = 4 ) m
  integer ( kind = 4 ) n

  integer ( kind = 4 ) a(m,n)
  integer ( kind = 4 ) irow1
  integer ( kind = 4 ) irow2
  integer ( kind = 4 ) row(n)
!
!  Check.
!
  if ( irow1 < 1 .or. m < irow1 ) then
    write ( *, '(a)' ) ' '
    write ( *, '(a)' ) 'I4ROW_SWAP - Fatal error!'
    write ( *, '(a)' ) '  IROW1 is out of range.'
    stop
  end if

  if ( irow2 < 1 .or. m < irow2 ) then
    write ( *, '(a)' ) ' '
    write ( *, '(a)' ) 'I4ROW_SWAP - Fatal error!'
    write ( *, '(a)' ) '  IROW2 is out of range.'
    stop
  end if

  if ( irow1 == irow2 ) then
    return
  end if

  row(1:n) = a(irow1,1:n)
  a(irow1,1:n) = a(irow2,1:n)
  a(irow2,1:n) = row(1:n)

  return
end subroutine i4row_swap

subroutine i4row_compare ( m, n, a, i, j, isgn )

!*****************************************************************************80
!
!! I4ROW_COMPARE compares two rows of an I4ROW.
!
!  Example:
!
!    Input:
!
!  M = 3, N = 4, I = 2, J = 3
!
!  A = (
!    1  2  3  4
!    5  6  7  8
!    9 10 11 12 )
!
!    Output:
!
!  ISGN = -1
!
!  Licensing:
!
!    This code is distributed under the GNU LGPL license. 
!
!  Modified:
!
!    14 November 1999
!
!  Author:
!
!    John Burkardt
!
!  Parameters:
!
!    Input, integer ( kind = 4 ) M, N, the number of rows and columns.
!
!    Input, integer ( kind = 4 ) A(M,N), an array of M rows of vectors of length N.
!
!    Input, integer ( kind = 4 ) I, J, the rows to be compared.
!    I and J must be between 1 and M.
!
!    Output, integer ( kind = 4 ) ISGN, the results of the comparison:
!    -1, row I < row J,
!     0, row I = row J,
!    +1, row J < row I.
!
  implicit none

  integer ( kind = 4 ) m
  integer ( kind = 4 ) n

  integer ( kind = 4 ) a(m,n)
  integer ( kind = 4 ) i
  integer ( kind = 4 ) isgn
  integer ( kind = 4 ) j
  integer ( kind = 4 ) k
!
!  Check that I and J are legal.
!
  if ( i < 1 ) then
    write ( *, '(a)' ) ' '
    write ( *, '(a)' ) 'I4ROW_COMPARE - Fatal error!'
    write ( *, '(a)' ) '  Row index I is less than 1.'
    write ( *, '(a,i8)' ) '  I = ', i
    stop
  else if ( m < i ) then
    write ( *, '(a)' ) ' '
    write ( *, '(a)' ) 'I4ROW_COMPARE - Fatal error!'
    write ( *, '(a)' ) '  Row index I is out of bounds.'
    write ( *, '(a,i8)' ) '  I = ', i
    write ( *, '(a,i8)' ) '  Maximum legal value is M = ', m
    stop
  end if

  if ( j < 1 ) then
    write ( *, '(a)' ) ' '
    write ( *, '(a)' ) 'I4ROW_COMPARE - Fatal error!'
    write ( *, '(a)' ) '  Row index J is less than 1.'
    write ( *, '(a,i8)' ) '  J = ', j
    stop
  else if ( m < j ) then
    write ( *, '(a)' ) ' '
    write ( *, '(a)' ) 'I4ROW_COMPARE - Fatal error!'
    write ( *, '(a)' ) '  Row index J is out of bounds.'
    write ( *, '(a,i8)' ) '  J = ', j
    write ( *, '(a,i8)' ) '  Maximum legal value is M = ', m
    stop
  end if

  isgn = 0

  if ( i == j ) then
    return
  end if

  k = 1

  do while ( k <= n )

    if ( a(i,k) < a(j,k) ) then
      isgn = -1
      return
    else if ( a(j,k) < a(i,k) ) then
      isgn = +1
      return
    end if

    k = k + 1

  end do

  return
end subroutine i4row_compare


subroutine reference_sample ( code, seed, r, s )

!*****************************************************************************80
!
!! REFERENCE_SAMPLE samples a reference element.
!
!  Discussion:
!
!    The routine either samples the unit triangle or the unit square.
!
!  Licensing:
!
!    This code is distributed under the GNU LGPL license.
!
!  Modified:
!
!    03 October 2005
!
!  Author:
!
!    John Burkardt
!
!  Parameters:
!
!    Input, character ( len = * ) CODE, identifies the element desired.
!    Legal values include 'Q4', 'Q8', 'Q9', 'Q12', 'Q16', 'QL', 'T3', 
!    'T4', 'T6' and 'T10'.
!
!    Input/output, integer ( kind = 4 ) SEED, a seed for the random number generator.
!
!    Output, real ( kind = 8 ) R, S, a random point in the reference element.
!
  implicit none

  character ( len = * ) code
  real    ( kind = 8 ) r
  real    ( kind = 8 ) r8_uniform_01 
  real    ( kind = 8 ) s
  integer ( kind = 4 ) seed

  if ( code(1:1) == 'Q' .or. code(1:1) == 'q' ) then

    r = r8_uniform_01 ( seed )
    s = r8_uniform_01 ( seed )

  else if ( code(1:1) == 'T' .or. code(1:1) == 't' ) then

    r = r8_uniform_01 ( seed )
    s = r8_uniform_01 ( seed )

    if ( 1.0D+00 < r + s ) then
      r = 1.0D+00 - r
      s = 1.0D+00 - s
    end if

  else

    write ( *, '(a)' ) ' '
    write ( *, '(a)' ) 'REFERENCE_SAMPLE - Fatal error!'
    write ( *, '(a)' ) '  Illegal code = "' // trim ( code ) // '".'
    stop

  end if

  return
end subroutine reference_sample

subroutine itable_write ( output_filename, m, n, table, header )

!*****************************************************************************80
!
!! ITABLE_WRITE writes an integer table file.
!
!  Licensing:
!
!    This code is distributed under the GNU LGPL license.
!
!  Modified:
!
!    20 July 2005
!
!  Author:
!
!    John Burkardt
!
!  Parameters:
!
!    Input, character ( len = * ) OUTPUT_FILENAME, the output filename.
!
!    Input, integer ( kind = 4 ) M, the spatial dimension.
!
!    Input, integer ( kind = 4 ) N, the number of points.
!
!    Input, integer ( kind = 4 ) TABLE(M,N), the table data.
!
!    Input, logical HEADER, is TRUE if the header is to be included.
!
  implicit none

  integer ( kind = 4 ) m
  integer ( kind = 4 ) n

  logical header
  integer ( kind = 4 ) ios
  character ( len = * ) output_filename
  integer ( kind = 4 ) output_unit
  integer ( kind = 4 ) table(m,n)

  call get_unit ( output_unit )

  open ( unit = output_unit, file = output_filename, &
    status = 'replace', iostat = ios )

  if ( ios /= 0 ) then
    write ( *, '(a)' ) ' '
    write ( *, '(a)' ) 'ITABLE_WRITE - Fatal error!'
    write ( *, '(a)' ) '  Could not open the output file:'
    write ( *, '(a)' ) '  "' // trim ( output_filename ) // '".'
    stop
  end if

  if ( header ) then
    call itable_header_write ( output_filename, output_unit, m, n )
  end if

  call itable_data_write ( output_unit, m, n, table )

  close ( unit = output_unit )

  return
end subroutine itable_write



subroutine r8table_write ( output_filename, m, n, table, header )

!*****************************************************************************80
!
!! R8TABLE_WRITE writes an R8TABLE file.
!
!  Licensing:
!
!    This code is distributed under the GNU LGPL license.
!
!  Modified:
!
!    20 July 2005
!
!  Author:
!
!    John Burkardt
!
!  Parameters:
!
!    Input, character ( len = * ) OUTPUT_FILENAME, the output filename.
!
!    Input, integer ( kind = 4 ) M, the spatial dimension.
!
!    Input, integer ( kind = 4 ) N, the number of points.
!
!    Input, real ( kind = 8 ) TABLE(M,N), the table data.
!
!    Input, logical HEADER, is TRUE if the header is to be included.
!
  implicit none

  integer ( kind = 4 ) m
  integer ( kind = 4 ) n

  logical header
  integer ( kind = 4 ) ios
  character ( len = * ) output_filename
  integer ( kind = 4 ) output_unit
  real    ( kind = 8 ) table(m,n)

  call get_unit ( output_unit )

  open ( unit = output_unit, file = output_filename, &
    status = 'replace', iostat = ios )

  if ( ios /= 0 ) then
    write ( *, '(a)' ) ' '
    write ( *, '(a)' ) 'R8TABLE_WRITE - Fatal error!'
    write ( *, '(a)' ) '  Could not open the output file.'
    stop
  end if

  if ( header ) then
    call r8table_header_write ( output_filename, output_unit, m, n )
  end if

  call r8table_data_write ( output_unit, m, n, table )

  close ( unit = output_unit )

  return
end

subroutine r8table_header_write ( output_filename, output_unit, m, n )

!*****************************************************************************80
!
!! R8TABLE_HEADER_WRITE writes the header to an R8TABLE file.
!
!  Licensing:
!
!    This code is distributed under the GNU LGPL license.
!
!  Modified:
!
!    07 September 2004
!
!  Author:
!
!    John Burkardt
!
!  Parameters:
!
!    Input, character ( len = * ) OUTPUT_FILENAME, the output filename.
!
!    Input, integer ( kind = 4 ) OUTPUT_UNIT, the output unit.
!
!    Input, integer ( kind = 4 ) M, the spatial dimension.
!
!    Input, integer ( kind = 4 ) N, the number of points.
!
  implicit none

  integer ( kind = 4 ) m
  integer ( kind = 4 ) n
  character ( len = * ) output_filename
  integer ( kind = 4 ) output_unit
  character ( len = 40 ) string
  real    ( kind = 8 ) , parameter :: x = 1.0D+00

  call timestring ( string )

  write ( output_unit, '(a)'       ) '#  ' // trim ( output_filename )
  write ( output_unit, '(a)'       ) '#  created by FEMPACK.F90'
  write ( output_unit, '(a)'       ) '#  at ' // trim ( string )
  write ( output_unit, '(a)'       ) '#'
  write ( output_unit, '(a,i8)'    ) '#  Spatial dimension M = ', m
  write ( output_unit, '(a,i8)'    ) '#  Number of points N = ', n
  write ( output_unit, '(a,g14.6)' ) '#  EPSILON (unit roundoff) = ', &
    epsilon ( x )
  write ( output_unit, '(a)'       ) '#'

  return
end

subroutine timestring ( string )

!*****************************************************************************80
!
!! TIMESTRING writes the current YMDHMS date into a string.
!
!  Example:
!
!    STRING = 'May 31 2001   9:45:54.872 AM'
!
!  Licensing:
!
!    This code is distributed under the GNU LGPL license.
!
!  Modified:
!
!    15 March 2003
!
!  Author:
!
!    John Burkardt
!
!  Parameters:
!
!    Output, character ( len = * ) STRING, contains the date information.
!    A character length of 40 should always be sufficient.
!
  implicit none

  character ( len = 8 ) ampm
  integer ( kind = 4 ) d
  character ( len = 8 ) date
  integer ( kind = 4 ) h
  integer ( kind = 4 ) m
  integer ( kind = 4 ) mm
  character ( len = 9 ), parameter, dimension(12) :: month = (/ &
    'January  ', 'February ', 'March    ', 'April    ', &
    'May      ', 'June     ', 'July     ', 'August   ', &
    'September', 'October  ', 'November ', 'December ' /)
  integer ( kind = 4 ) n
  integer ( kind = 4 ) s
  character ( len = * ) string
  character ( len = 10 ) time
  integer ( kind = 4 ) values(8)
  integer ( kind = 4 ) y
  character ( len = 5 ) zone

  call date_and_time ( date, time, zone, values )

  y = values(1)
  m = values(2)
  d = values(3)
  h = values(5)
  n = values(6)
  s = values(7)
  mm = values(8)

  if ( h < 12 ) then
    ampm = 'AM'
  else if ( h == 12 ) then
    if ( n == 0 .and. s == 0 ) then
      ampm = 'Noon'
    else
      ampm = 'PM'
    end if
  else
    h = h - 12
    if ( h < 12 ) then
      ampm = 'PM'
    else if ( h == 12 ) then
      if ( n == 0 .and. s == 0 ) then
        ampm = 'Midnight'
      else
        ampm = 'AM'
      end if
    end if
  end if

  write ( string, '(a,1x,i2,1x,i4,2x,i2,a1,i2.2,a1,i2.2,a1,i3.3,1x,a)' ) &
    trim ( month(m) ), d, y, h, ':', n, ':', s, '.', mm, trim ( ampm )

  return
end subroutine timestring



subroutine itable_data_write ( output_unit, m, n, table )

!*****************************************************************************80
!
!! ITABLE_DATA_WRITE writes data to an integer table file.
!
!  Discussion:
!
!    This routine writes a single line of output for each point,
!    containing its spatial coordinates.
!
!  Licensing:
!
!    This code is distributed under the GNU LGPL license.
!
!  Modified:
!
!    11 March 2005
!
!  Author:
!
!    John Burkardt
!
!  Parameters:
!
!    Input, integer ( kind = 4 ) OUTPUT_UNIT, the output unit.
!
!    Input, integer ( kind = 4 ) M, the spatial dimension.
!
!    Input, integer ( kind = 4 ) N, the number of points.
!
!    Input, integer ( kind = 4 ) TABLE(M,N), the table data.
!
  implicit none

  integer ( kind = 4 ) m
  integer ( kind = 4 ) n

  integer ( kind = 4 ) output_unit
  integer ( kind = 4 ) j
  character ( len = 30 ) string
  integer ( kind = 4 ) table(m,n)
!
!  Create the format string.
!
  write ( string, '(a1,i8,a4)' ) '(', m, 'i10)'
  call s_blank_delete ( string )

  do j = 1, n
    write ( output_unit, string ) table(1:m,j)
  end do

  return
end
subroutine itable_header_write ( output_filename, output_unit, m, n )

!*****************************************************************************80
!
!! ITABLE_HEADER_WRITE writes the header to an integer table file.
!
!  Licensing:
!
!    This code is distributed under the GNU LGPL license.
!
!  Modified:
!
!    04 June 2004
!
!  Author:
!
!    John Burkardt
!
!  Parameters:
!
!    Input, character ( len = * ) OUTPUT_FILENAME, the output filename.
!
!    Input, integer ( kind = 4 ) OUTPUT_UNIT, the output unit.
!
!    Input, integer ( kind = 4 ) M, the spatial dimension.
!
!    Input, integer ( kind = 4 ) N, the number of points.
!
  implicit none

  integer ( kind = 4 ) m
  integer ( kind = 4 ) n
  character ( len = * ) output_filename
  integer ( kind = 4 ) output_unit
  character ( len = 40 ) string

  call timestring ( string )

  write ( output_unit, '(a)'       ) '#  ' // trim ( output_filename )
  write ( output_unit, '(a)'       ) '#  created by TABLE_IO.F90'
  write ( output_unit, '(a)'       ) '#  at ' // trim ( string )
  write ( output_unit, '(a)'       ) '#'
  write ( output_unit, '(a,i8)'    ) '#  Spatial dimension M = ', m
  write ( output_unit, '(a,i8)'    ) '#  Number of points N = ', n
  write ( output_unit, '(a)'       ) '#'

  return
end
function r8_uniform_01 ( seed )

!*****************************************************************************80
!
!! R8_UNIFORM_01 returns a unit pseudorandom R8.
!
!  Discussion:
!
!    An R8 is a real ( kind = 8 ) value.
!
!    For now, the input quantity SEED is an integer variable.
!
!    This routine implements the recursion
!
!      seed = 16807 * seed mod ( 2**31 - 1 )
!      r8_uniform_01 = seed / ( 2**31 - 1 )
!
!    The integer arithmetic never requires more than 32 bits,
!    including a sign bit.
!
!    If the initial seed is 12345, then the first three computations are
!
!      Input     Output      R8_UNIFORM_01
!      SEED      SEED
!
!         12345   207482415  0.096616
!     207482415  1790989824  0.833995
!    1790989824  2035175616  0.947702
!
!  Licensing:
!
!    This code is distributed under the GNU LGPL license.
!
!  Modified:
!
!    05 July 2006
!
!  Author:
!
!    John Burkardt
!
!  Reference:
!
!    Paul Bratley, Bennett Fox, Linus Schrage,
!    A Guide to Simulation,
!    Springer Verlag, pages 201-202, 1983.
!
!    Pierre L'Ecuyer,
!    Random Number Generation,
!    in Handbook of Simulation,
!    edited by Jerry Banks,
!    Wiley Interscience, page 95, 1998.
!
!    Bennett Fox,
!    Algorithm 647:
!    Implementation and Relative Efficiency of Quasirandom
!    Sequence Generators,
!    ACM Transactions on Mathematical Software,
!    Volume 12, Number 4, pages 362-376, 1986.
!
!    Peter Lewis, Allen Goodman, James Miller
!    A Pseudo-Random Number Generator for the System/360,
!    IBM Systems Journal,
!    Volume 8, pages 136-143, 1969.
!
!  Parameters:
!
!    Input/output, integer ( kind = 4 ) SEED, the "seed" value, which should
!    NOT be 0. On output, SEED has been updated.
!
!    Output, real ( kind = 8 ) R8_UNIFORM_01, a new pseudorandom variate,
!    strictly between 0 and 1.
!
  implicit none

  integer ( kind = 4 ) k
  real    ( kind = 8 ) r8_uniform_01
  integer ( kind = 4 ) seed

  if ( seed == 0 ) then
    write ( *, '(a)' ) ' '
    write ( *, '(a)' ) 'R8_UNIFORM_01 - Fatal error!'
    write ( *, '(a)' ) '  Input value of SEED = 0.'
    stop
  end if

  k = seed / 127773

  seed = 16807 * ( seed - k * 127773 ) - k * 2836

  if ( seed < 0 ) then
    seed = seed + 2147483647
  end if
!
!  Although SEED can be represented exactly as a 32 bit integer,
!  it generally cannot be represented exactly as a 32 bit real number!
!
  r8_uniform_01 = real ( seed, kind = 8 ) * 4.656612875D-10

  return
end function r8_uniform_01
subroutine get_unit ( iunit )

!*****************************************************************************80
!
!! GET_UNIT returns a free FORTRAN unit number.
!
!  Discussion:
!
!    A "free" FORTRAN unit number is an integer between 1 and 99 which
!    is not currently associated with an I/O device.  A free FORTRAN unit
!    number is needed in order to open a file with the OPEN command.
!
!    If IUNIT = 0, then no free FORTRAN unit could be found, although
!    all 99 units were checked (except for units 5, 6 and 9, which
!    are commonly reserved for console I/O).
!
!    Otherwise, IUNIT is an integer between 1 and 99, representing a
!    free FORTRAN unit.  Note that GET_UNIT assumes that units 5 and 6
!    are special, and will never return those values.
!
!  Licensing:
!
!    This code is distributed under the GNU LGPL license.
!
!  Modified:
!
!    18 September 2005
!
!  Author:
!
!    John Burkardt
!
!  Parameters:
!
!    Output, integer ( kind = 4 ) IUNIT, the free unit number.
!
  implicit none

  integer ( kind = 4 ) i
  integer ( kind = 4 ) ios
  integer ( kind = 4 ) iunit
  logical lopen

  iunit = 0

  do i = 1, 99

    if ( i /= 5 .and. i /= 6 .and. i /= 9 ) then

      inquire ( unit = i, opened = lopen, iostat = ios )

      if ( ios == 0 ) then
        if ( .not. lopen ) then
          iunit = i
          return
        end if
      end if

    end if

  end do

  return
end subroutine get_unit

subroutine r8table_data_write ( output_unit, m, n, table )

!*****************************************************************************80
!
!! R8TABLE_DATA_WRITE writes data to an R8TABLE file.
!
!  Discussion:
!
!    This routine writes a single line of output for each point,
!    containing its spatial coordinates.
!
!  Licensing:
!
!    This code is distributed under the GNU LGPL license.
!
!  Modified:
!
!    07 September 2004
!
!  Author:
!
!    John Burkardt
!
!  Parameters:
!
!    Input, integer ( kind = 4 ) OUTPUT_UNIT, the output unit.
!
!    Input, integer ( kind = 4 ) M, the spatial dimension.
!
!    Input, integer ( kind = 4 ) N, the number of points.
!
!    Input, real ( kind = 8 ) TABLE(M,N), the table data.
!
  implicit none

  integer ( kind = 4 ) m
  integer ( kind = 4 ) n

  integer ( kind = 4 ) output_unit
  integer ( kind = 4 ) j
  character ( len = 30 ) string
  real    ( kind = 8 ) table(m,n)
!
!  Create the format string.
!
  write ( string, '(a1,i8,a1,i8,a1,i8,a1)' ) '(', m, 'g', 14, '.', 6, ')'
  call s_blank_delete ( string )

  do j = 1, n
    write ( output_unit, string ) table(1:m,j)
  end do

  return
end subroutine r8table_data_write
subroutine s_blank_delete ( s )

!*****************************************************************************80
!
!! S_BLANK_DELETE removes blanks from a string, left justifying the remainder.
!
!  Discussion:
!
!    All TAB characters are also removed.
!
!  Licensing:
!
!    This code is distributed under the GNU LGPL license.
!
!  Modified:
!
!    26 July 1998
!
!  Author:
!
!    John Burkardt
!
!  Parameters:
!
!    Input/output, character ( len = * ) S, the string to be transformed.
!
  implicit none

  character c
  integer ( kind = 4 ) get
  integer ( kind = 4 ) put
  integer ( kind = 4 ) nchar
  character ( len = * ) s
  character, parameter :: TAB = char ( 9 )

  put = 0
  nchar = len_trim ( s )

  do get = 1, nchar

    c = s(get:get)

    if ( c /= ' ' .and. c /= TAB ) then
      put = put + 1
      s(put:put) = c
    end if

  end do

  s(put+1:nchar) = ' '

  return
end subroutine s_blank_delete


RECURSIVE SUBROUTINE quick_sort(list, order,n)

! Quick sort routine from:
! Brainerd, W.S., Goldberg, C.H. & Adams, J.C. (1990) "Programmer's Guide to
! Fortran 90", McGraw-Hill  ISBN 0-07-000248-7, pages 149-150.
! Modified by Alan Miller to include an associated integer array which gives
! the positions of the elements in the original order.

IMPLICIT NONE

integer n
INTEGER, DIMENSION (n), INTENT(IN OUT)  :: list
INTEGER, DIMENSION (n), INTENT(OUT)  :: order

! Local variable
INTEGER :: i

DO i = 1, SIZE(list)
  order(i) = i
END DO

CALL quick_sort_1(1, SIZE(list))

CONTAINS

RECURSIVE SUBROUTINE quick_sort_1(left_end, right_end)

INTEGER, INTENT(IN) :: left_end, right_end

!     Local variables
INTEGER             :: i, j, itemp
INTEGER             :: reference, temp
INTEGER, PARAMETER  :: max_simple_sort_size = 6

IF (right_end < left_end + max_simple_sort_size) THEN
  ! Use interchange sort for small lists
  CALL interchange_sort(left_end, right_end)

ELSE
  ! Use partition ("quick") sort
  reference = list((left_end + right_end)/2)
  i = left_end - 1; j = right_end + 1

  DO
    ! Scan list from left end until element >= reference is found
    DO
      i = i + 1
      IF (list(i) >= reference) EXIT
    END DO
    ! Scan list from right end until element <= reference is found
    DO
      j = j - 1
      IF (list(j) <= reference) EXIT
    END DO


    IF (i < j) THEN
      ! Swap two out-of-order elements
      temp = list(i); list(i) = list(j); list(j) = temp
      itemp = order(i); order(i) = order(j); order(j) = itemp
    ELSE IF (i == j) THEN
      i = i + 1
      EXIT
    ELSE
      EXIT
    END IF
  END DO

  IF (left_end < j) CALL quick_sort_1(left_end, j)
  IF (i < right_end) CALL quick_sort_1(i, right_end)
END IF

END SUBROUTINE quick_sort_1


SUBROUTINE interchange_sort(left_end, right_end)

INTEGER, INTENT(IN) :: left_end, right_end

!     Local variables
INTEGER             :: i, j, itemp
INTEGER             :: temp

DO i = left_end, right_end - 1
  DO j = i+1, right_end
    IF (list(i) > list(j)) THEN
      temp = list(i); list(i) = list(j); list(j) = temp
      itemp = order(i); order(i) = order(j); order(j) = itemp
    END IF
  END DO
END DO

END SUBROUTINE interchange_sort

END SUBROUTINE quick_sort


