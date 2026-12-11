using NCDatasets, Dates, Downloads

num_days = 2
start_date = Date(2026, 12, 1)
dates = [start_date + Day(i) for i in 0:(num_days-1)]
cycles = ["05", "11", "17", "23"]

destination_dir = "datafiles"
mkpath(destination_dir)

println("Attempting to download SJROFS fields.nowcast files for $num_days days...")

total_ok = 0
total_fail = 0

for date in dates
    yyyy = string(year(date))
    mm = lpad(string(month(date)), 2, "0")
    dd = lpad(string(day(date)), 2, "0")
    yyyymmdd = yyyy * mm * dd

    catalog_url = "https://opendap.co-ops.nos.noaa.gov/thredds/catalog/NOAA/SJROFS/MODELS/$yyyy/$mm/$dd/catalog.html"

    html = ""
    try
        catalog_tmp = IOBuffer()
        Downloads.download(catalog_url, catalog_tmp)
        html = String(take!(catalog_tmp))
    catch e
        println("Could not read catalog for $yyyymmdd. Error: ", e)
        continue
    end

    for cycle in cycles
        filename = "sjrofs.t$(cycle)z.$yyyymmdd.fields.nowcast.nc"

        if !occursin(filename, html)
            println("File not listed in catalog: $filename")
            continue
        end

        thredds_url = "https://opendap.co-ops.nos.noaa.gov/thredds/fileServer/NOAA/SJROFS/MODELS/$yyyy/$mm/$dd/$filename"
        local_file = joinpath(destination_dir, "st_johns_salinity_$(yyyymmdd)_t$(cycle)z_nowcast.nc")

        if isfile(local_file)
            println("  Skipping $local_file (Already exists)")
            continue
        end

        try
            print("  Downloading $filename... ")
            Downloads.download(thredds_url, local_file)
            println("Success!")
            global total_ok += 1
        catch e
            println("Failed. Error: ", e)
            global total_fail += 1
        end
    end
end

println("\nDone. Successful new downloads: $total_ok | Failed: $total_fail")