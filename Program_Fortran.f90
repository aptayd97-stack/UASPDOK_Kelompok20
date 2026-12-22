program zppi_selat_bali
  use, intrinsic :: iso_fortran_env, only: real64
  implicit none
  integer, parameter :: dp = real64
  real(dp), parameter :: W_CHL = 0.6_dp, W_SST = 0.4_dp, EPS = 1.0e-9_dp
  integer :: unit_in, unit_out, ios, n, n1, n2, n3, n4
  real(dp) :: lat_in, lon_in, chl_in, sst_in, index_zppi
  real(dp) :: chl_sum, chl_sum2, sst_sum, sst_sum2
  real(dp) :: chl_min, chl_max, sst_min, sst_max
  real(dp) :: chl_mean, sst_mean, chl_sd, sst_sd, variance
  real(dp) :: hotspot_chl, hotspot_lat, hotspot_lon
  integer :: score_chl, score_sst
  character(len=32) :: category
  character(len=256) :: input_file, output_file
  logical :: found_hotspot

  input_file = 'data_zppi.txt'
  output_file = 'hasil_zppi_fortran.csv'
  call run_unit_tests()

  open(newunit=unit_in, file=trim(input_file), status='old', action='read', iostat=ios)
  if (ios /= 0) then
    print *, 'ERROR: Tidak dapat membuka ', trim(input_file)
    stop 1
  end if
  open(newunit=unit_out, file=trim(output_file), status='replace', action='write', iostat=ios)
  if (ios /= 0) then
    print *, 'ERROR: Tidak dapat membuat ', trim(output_file)
    close(unit_in)
    stop 1
  end if

  write(unit_out,'(A)') 'lat,lon,chl,sst,skor_chl,skor_sst,indeks_zppi,kategori'
  n=0; n1=0; n2=0; n3=0; n4=0
  chl_sum=0.0_dp; chl_sum2=0.0_dp; sst_sum=0.0_dp; sst_sum2=0.0_dp
  chl_min=huge(1.0_dp); chl_max=-huge(1.0_dp)
  sst_min=huge(1.0_dp); sst_max=-huge(1.0_dp)
  hotspot_chl=-1.0_dp; hotspot_lat=0.0_dp; hotspot_lon=0.0_dp
  found_hotspot=.false.

  do
    read(unit_in,*,iostat=ios) lat_in, lon_in, chl_in, sst_in
    if (ios < 0) exit
    if (ios > 0) then
      print *, 'PERINGATAN: baris tidak terbaca dilewati.'
      cycle
    end if
    if (.not. valid_record(lat_in,lon_in,chl_in,sst_in)) then
      print *, 'PERINGATAN: data tidak valid dilewati.'
      cycle
    end if

    n=n+1
    score_chl=score_chl_fn(chl_in)
    score_sst=score_sst_fn(sst_in)
    index_zppi=W_CHL*real(score_chl,dp)+W_SST*real(score_sst,dp)
    category=classify_zppi(index_zppi)

    select case(trim(category))
    case('Sangat Potensial'); n1=n1+1
    case('Potensial'); n2=n2+1
    case('Cukup Potensial'); n3=n3+1
    case default; n4=n4+1
    end select

    chl_sum=chl_sum+chl_in; chl_sum2=chl_sum2+chl_in*chl_in
    sst_sum=sst_sum+sst_in; sst_sum2=sst_sum2+sst_in*sst_in
    chl_min=min(chl_min,chl_in); chl_max=max(chl_max,chl_in)
    sst_min=min(sst_min,sst_in); sst_max=max(sst_max,sst_in)

    if (sst_in >= 25.0_dp .and. sst_in <= 28.0_dp) then
      if (.not. found_hotspot .or. chl_in > hotspot_chl) then
        found_hotspot=.true.; hotspot_chl=chl_in
        hotspot_lat=lat_in; hotspot_lon=lon_in
      end if
    end if

    write(unit_out,'(F0.4,A,F0.4,A,F0.4,A,F0.2,A,I0,A,I0,A,F0.2,A,A)') &
      lat_in,',',lon_in,',',chl_in,',',sst_in,',',score_chl,',',score_sst,',',index_zppi,',',trim(category)
  end do
  close(unit_in); close(unit_out)

  if (n == 0) then
    print *, 'Tidak ada data valid pada ', trim(input_file)
    stop 1
  end if

  chl_mean=chl_sum/real(n,dp); sst_mean=sst_sum/real(n,dp)
  chl_sd=0.0_dp; sst_sd=0.0_dp
  if (n > 1) then
    variance=(chl_sum2-chl_sum*chl_sum/real(n,dp))/real(n-1,dp)
    chl_sd=sqrt(max(variance,0.0_dp))
    variance=(sst_sum2-sst_sum*sst_sum/real(n,dp))/real(n-1,dp)
    sst_sd=sqrt(max(variance,0.0_dp))
  end if

  print '(A)', '========================================================='
  print '(A)', ' IDENTIFIKASI ZPPI PERAIRAN SELAT BALI - FORTRAN'
  print '(A,I0)', ' Total titik laut valid (n): ', n
  print '(A)', '---------------------------------------------------------'
  print '(A)', 'Kelas  Kategori                 Jumlah   Persentase'
  print '(A,I0,A,F7.2,A)', '1      Sangat Potensial         ',n1,'   ',100.0_dp*n1/n,' %'
  print '(A,I0,A,F7.2,A)', '2      Potensial                ',n2,'   ',100.0_dp*n2/n,' %'
  print '(A,I0,A,F7.2,A)', '3      Cukup Potensial          ',n3,'   ',100.0_dp*n3/n,' %'
  print '(A,I0,A,F7.2,A)', '4      Tidak Potensial          ',n4,'   ',100.0_dp*n4/n,' %'
  print '(A)', '---------------------------------------------------------'
  print '(A)', 'Statistik deskriptif:'
  print '(A)', 'Variabel              min       max      rata-rata  std dev'
  print '(A,4F11.4)', 'CHL (mg/m3)       ',chl_min,chl_max,chl_mean,chl_sd
  print '(A,4F11.4)', 'SST (derajat C)   ',sst_min,sst_max,sst_mean,sst_sd
  if (found_hotspot) then
    print '(A,F10.4,A,F10.4,A,F10.4,A)', 'Hotspot terbaik: lat=',hotspot_lat,', lon=',hotspot_lon,', CHL=',hotspot_chl,' mg/m3'
  else
    print '(A)', 'Hotspot terbaik: tidak ditemukan (tidak ada titik dengan SST 25-28 C).'
  end if
  print '(A,A)', 'Hasil per titik disimpan di ',trim(output_file)

contains
  integer function score_chl_fn(chl) result(score)
    real(dp), intent(in) :: chl
    if (chl >= 0.80_dp) then
      score=3
    else if (chl >= 0.50_dp) then
      score=2
    else
      score=1
    end if
  end function score_chl_fn

  integer function score_sst_fn(sst) result(score)
    real(dp), intent(in) :: sst
    if (sst >= 25.0_dp .and. sst <= 28.0_dp) then
      score=3
    else if ((sst >= 24.0_dp .and. sst < 25.0_dp) .or. (sst > 28.0_dp .and. sst <= 29.0_dp)) then
      score=2
    else
      score=1
    end if
  end function score_sst_fn

  function classify_zppi(idx) result(label)
    real(dp), intent(in) :: idx
    character(len=32) :: label
    if (idx >= 2.60_dp-EPS) then
      label='Sangat Potensial'
    else if (idx >= 2.00_dp-EPS) then
      label='Potensial'
    else if (idx >= 1.40_dp-EPS) then
      label='Cukup Potensial'
    else
      label='Tidak Potensial'
    end if
  end function classify_zppi

  logical function valid_record(lat,lon,chl,sst)
    real(dp), intent(in) :: lat,lon,chl,sst
    valid_record = abs(lat)<=90.0_dp .and. abs(lon)<=180.0_dp .and. chl>=0.0_dp .and. sst>-5.0_dp .and. sst<50.0_dp
  end function valid_record

  subroutine run_unit_tests()
    integer :: failures
    failures=0
    if (score_chl_fn(0.49_dp)/=1) failures=failures+1
    if (score_chl_fn(0.50_dp)/=2) failures=failures+1
    if (score_chl_fn(0.80_dp)/=3) failures=failures+1
    if (score_sst_fn(24.5_dp)/=2) failures=failures+1
    if (score_sst_fn(26.0_dp)/=3) failures=failures+1
    if (score_sst_fn(29.0_dp)/=2) failures=failures+1
    if (trim(classify_zppi(2.60_dp))/='Sangat Potensial') failures=failures+1
    if (trim(classify_zppi(2.00_dp))/='Potensial') failures=failures+1
    if (trim(classify_zppi(1.40_dp))/='Cukup Potensial') failures=failures+1
    if (trim(classify_zppi(1.00_dp))/='Tidak Potensial') failures=failures+1
    if (failures==0) then
      print '(A)', 'Uji fungsi dasar: LULUS (10 pemeriksaan batas dan kategori).'
    else
      print '(A,I0)', 'Uji fungsi dasar: GAGAL, jumlah kegagalan = ',failures
      stop 2
    end if
  end subroutine run_unit_tests
end program zppi_selat_bali
