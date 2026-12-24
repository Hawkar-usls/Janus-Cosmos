using KM3io
f=ROOTFile(ARGS[1])
stream=f.online.timeslices.L1
@assert length(stream)==3
count=0
open(ARGS[2],"w") do io
    println(io,"slice,dom,channel,tdc,tot")
    for (i,ts) in enumerate(stream)
        @show ts.header
        @assert length(unique([frame.module_id for frame in ts.frames]))==length(ts.frames)
        for frame in ts.frames
            for hit in frame.hits
                println(io,i-1,",",frame.module_id,",",Int(hit.channel_id),",",Int(hit.t),",",Int(hit.tot))
            end
        end
    end
end
@show sum(length(frame.hits) for ts in stream for frame in ts.frames)
@assert sum(length(frame.hits) for ts in stream for frame in ts.frames)==503333
