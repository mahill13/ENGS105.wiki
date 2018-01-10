	program first
		implicit none

		! declare variables
		integer :: i, j, ndim, mdim
		character*200 :: cjunk
		real*8, allocatable, dimension(:,:) :: A,B,At,C		! matrix A,B,C with flexible max size
		real*8, allocatable, dimension(:) :: diag, diag2		
		real*8 :: maxA, minA, total, mean_square
		real*8 :: temp, meanval, rmsval, max_val

		ndim = 1200
		mdim = 6

		!open .dat file
		open( unit=9, file='hw0.dat')				! open the dat file with lun 9

		!read
		read(9,*) cjunk 					! read first line into character var
		read(9, '(a39,i4,a15,i1)') cjunk,ndim,cjunk,mdim	! read second line into dimensions

		allocate( A(ndim,mdim) )				! fix the size of A
		allocate( B(mdim,mdim) )				! fix size of B (6x6)		
		do i = 1,ndim 
			read(9,*) (A(i,j), j=1,mdim)			! put in values of A
		end do
		close(9)						! close the file, release lun

		! find max, min, mean-squared entries
		maxA = maxval( A )
		minA = minval( A )

		total = 0
		do i = 1,ndim
			do j = 1,mdim
				total = total + A(i,j)**2	
			enddo
		enddo
		mean_square = total / 7200

		print *, 'Max of A: ', maxA
		print *, 'Min of A: ', minA
		print *, 'Mean-squared: ', mean_square

		! compute B = A'A
		At = transpose(A)
		B = matmul(At,A)
	
		open( unit=10, file='B.dat')				! writes B to an ascii file ( B.dat )
		do i=1,mdim
			write(10,*) (B(i,j), j=1,mdim)
		enddo
		deallocate(B) 						! release space held for B
		close(10)

		! part 3
		! read the file B.dat and extract diagonal
		open( unit=11, file='B.dat')				! open the dat file with lun 11	
		allocate( B(mdim,mdim) )		
		do i = 1,mdim 
			read(11,*) (B(i,j), j=1,mdim)			! put in values of B
		enddo
		close(11)
		
		allocate(diag(mdim))					! create proper size of diag matrix
		do i=1,mdim
			diag(i) = B(i,i)
		enddo
		
		open( unit=12, file='diag.dat' )			! write diag to file
		do i=1,mdim
			write(12,*) diag(i)
		enddo
		close(12)

		! part 5
		!Compute symmetry check for B. Report the Mean, RMS and Max values of this measure.
		meanval = 0
		rmsval  = 0
		max_val = -1
		do i=1,mdim
			do j=1,mdim
				temp = abs((B(i,j)-B(j,i)))
				if (temp.gt.max_val) then 
				max_val = temp
				endif				
				meanval = meanval+temp
				rmsval  = rmsval + temp**2
			enddo
		enddo
		meanval = meanval / (mdim*mdim)
		rmsval  = sqrt( rmsval / (mdim*mdim) )

		print *, ' ' 
		print *, 'Symmetry Check of B'
		print *, 'Max val: ', max_val
		print *, 'Mean: ', meanval
		print *, 'RMS: ', rmsval
		

		!Do the same for a normalized version of the symmetry measure: abs[(Bij-Bji)/((Bij+Bji)/2.)]. 
		meanval = 0
		rmsval  = 0
		max_val = -1
		do i=1,mdim
			do j=1,mdim
				temp = abs( (B(i,j)-B(j,i)) / (B(i,j)+B(j,i)) / 2. )
				if (temp.gt.max_val) then 
				max_val = temp
				endif				
				meanval = meanval+temp
				rmsval  = rmsval + temp**2
			enddo
		enddo
		meanval = meanval / (mdim*mdim)
		rmsval  = sqrt( rmsval / (mdim*mdim) )

		print *, ' ' 
		print *, 'Normalized Symmetry Check of B'
		print *, 'Max val: ', max_val
		print *, 'Mean: ', meanval
		print *, 'RMS: ', rmsval


		print *, ' ' 
		print *, '3rd Row of B: '
		print *, B(3,:)

		print *, ' ' 
		print *, '2nd Subdiagonal: '
		do i=1,mdim-2
			print *, B(i+2,i)
		enddo


		! Computes C = AA', write the result to C.dat
		At = transpose(A)
		C = matmul(A,At)
	
		open( unit=13, file='C.dat')				! writes C to an ascii file ( C.dat )
		do i=1,ndim
			write(13,*) (C(i,j), j=1,ndim)
		enddo
		deallocate(C) 						! release space held for C
		close(13)

		! part 3
		! read the file B.dat and extract diagonal
		open( unit=14, file='C.dat')				! open the dat file with lun 14	
		allocate( C(ndim,ndim) )		
		do i = 1,ndim 
			read(14,*) (C(i,j), j=1,ndim)			! put in values of B
		enddo
		close(14)
		
		allocate(diag2(ndim))					! create proper size of diag matrix
		do i=1,ndim
			diag2(i) = C(i,i)
		enddo
		
		open( unit=15, file='diag2.dat' )			! write diag to file
		do i=1,ndim
			write(15,*) diag2(i)
		enddo
		close(15)

		! part 5
		!Compute symmetry check for B. Report the Mean, RMS and Max values of this measure.
		meanval = 0
		rmsval  = 0
		max_val = -1
		do i=1,ndim
			do j=1,ndim
				temp = abs((C(i,j)-C(j,i)))
				if (temp.gt.max_val) then 
				max_val = temp
				endif				
				meanval = meanval+temp
				rmsval  = rmsval + temp**2
			enddo
		enddo
		meanval = meanval / (mdim*mdim)
		rmsval  = sqrt( rmsval / (mdim*mdim) )

		print *, ' ' 
		print *, 'Symmetry Check of C'
		print *, 'Max val: ', max_val
		print *, 'Mean: ', meanval
		print *, 'RMS: ', rmsval
		

		!Do the same for a normalized version of the symmetry measure: abs[(Bij-Bji)/((Bij+Bji)/2.)]. 
		meanval = 0
		rmsval  = 0
		max_val = -1
		do i=1,ndim
			do j=1,ndim
				temp = abs( (C(i,j)-C(j,i)) / (C(i,j)+C(j,i)) / 2. )
				if (temp.gt.max_val) then 
				max_val = temp
				endif				
				meanval = meanval+temp
				rmsval  = rmsval + temp**2
			enddo
		enddo
		meanval = meanval / (mdim*mdim)
		rmsval  = sqrt( rmsval / (mdim*mdim) )

		print *, ' ' 
		print *, 'Normalized Symmetry Check of C'
		print *, 'Max val: ', max_val
		print *, 'Mean: ', meanval
		print *, 'RMS: ', rmsval


		print *, ' ' 
		print *, '3rd Row of C: '
		print *, C(3,:)

		print *, ' ' 
		print *, '2nd Subdiagonal: '
		do i=1,ndim-2
			print *, C(i+2,i)
		enddo		
	end program first
