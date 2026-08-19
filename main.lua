local bit = bit32 or bit or require("bit")
local yieldWait = (task and task.wait) or wait

local function u16(s,p)
    local a,b=s:byte(p,p+1)
    if not a then return 0 end
    return a+(b or 0)*256
end

local function u32(s,p)
    local a,b,c,d=s:byte(p,p+3)
    if not a then return 0 end
    return a+(b or 0)*256+(c or 0)*65536+(d or 0)*16777216
end

local function revbits(v,n)
    local r=0
    for i=1,n do
        r=r*2+bit.band(v,1)
        v=bit.rshift(v,1)
    end
    return r
end

local lastYieldTime = os.clock()
local function checkYield()
    if os.clock() - lastYieldTime > 0.015 then
        yieldWait()
        lastYieldTime = os.clock()
    end
end

local function Huffman(lengths)
    local count={}
    for i=0,15 do count[i]=0 end
    for _,n in ipairs(lengths) do
        if n>0 then count[n]=count[n]+1 end
    end
    local nextCode={}
    local code=0
    for bits=1,15 do
        code=(code+(count[bits-1] or 0))*2
        nextCode[bits]=code
    end
    local table={}
    local maxBits=0
    for sym,len in ipairs(lengths) do
        if len>0 then
            local c=nextCode[len]
            nextCode[len]=c+1
            c=revbits(c,len)
            table[len.."|"..c]=sym-1
            if len>maxBits then maxBits=len end
        end
    end
    return table,maxBits
end

local function Deflate(data)
    local pos=1
    local bitbuf=0
    local bitcount=0
    local out={}
    local outLen=0

    local function readbits(n)
        while bitcount<n do
            local b=data:byte(pos)
            if not b then error("Invalid DEFLATE stream") end
            pos=pos+1
            bitbuf=bit.bor(bitbuf,bit.lshift(b,bitcount))
            bitcount=bitcount+8
        end
        local v=bit.band(bitbuf,2^n-1)
        bitbuf=bit.rshift(bitbuf,n)
        bitcount=bitcount-n
        return v
    end

    local function decode(huff,maxBits)
        local code=0
        for n=1,maxBits do
            code=code+readbits(1)*2^(n-1)
            local sym=huff[n.."|"..code]
            if sym~=nil then return sym end
        end
        error("Invalid Huffman code")
    end

    local fixedLit,fixedLitBits,fixedDist,fixedDistBits
    do
        local ll={}
        for i=0,287 do
            if i<=143 then ll[#ll+1]=8 elseif i<=255 then ll[#ll+1]=9 elseif i<=279 then ll[#ll+1]=7 else ll[#ll+1]=8 end
        end
        local dd={}
        for i=1,32 do dd[i]=5 end
        fixedLit,fixedLitBits=Huffman(ll)
        fixedDist,fixedDistBits=Huffman(dd)
    end

    local function dynamic()
        local HLIT=readbits(5)+257
        local HDIST=readbits(5)+1
        local HCLEN=readbits(4)+4
        local order={16,17,18,0,8,7,9,6,10,5,11,4,12,3,13,2,14,1,15}
        local cl={}
        for i=1,19 do cl[i]=0 end
        for i=1,HCLEN do cl[order[i]+1]=readbits(3) end
        local ch,cb=Huffman(cl)
        local lengths={}
        local total=HLIT+HDIST
        while #lengths<total do
            local sym=decode(ch,cb)
            if sym<=15 then
                lengths[#lengths+1]=sym
            elseif sym==16 then
                local rep=readbits(2)+3
                local val=lengths[#lengths]
                for i=1,rep do lengths[#lengths+1]=val end
            elseif sym==17 then
                local rep=readbits(3)+3
                for i=1,rep do lengths[#lengths+1]=0 end
            elseif sym==18 then
                local rep=readbits(7)+11
                for i=1,rep do lengths[#lengths+1]=0 end
            end
        end
        local lit,dist={},{}
        for i=1,HLIT do lit[i]=lengths[i] end
        for i=1,HDIST do dist[i]=lengths[HLIT+i] end
        local lh,lb=Huffman(lit)
        local dh,db=Huffman(dist)
        return lh,lb,dh,db
    end

    local lengthBase={3,4,5,6,7,8,9,10,11,13,15,17,19,23,27,31,35,43,51,59,67,83,99,115,131,163,195,227,258}
    local lengthExtra={0,0,0,0,0,0,0,0,1,1,1,1,2,2,2,2,3,3,3,3,4,4,4,4,5,5,5,5,0}
    local distBase={1,2,3,4,5,7,9,13,17,25,33,49,65,97,129,193,257,385,513,769,1025,1537,2049,3073,4097,6145,8193,12289,16385,24577}
    local distExtra={0,0,0,0,1,1,2,2,3,3,4,4,5,5,6,6,7,7,8,8,9,9,10,10,11,11,12,12,13,13}

    local function emitByte(b)
        outLen=outLen+1
        out[outLen]=b
    end

    local final=false
    local loopCounter = 0
    while not final do
        final=readbits(1)==1
        local typ=readbits(2)

        if typ==0 then
            bitbuf=0; bitcount=0
            local len=readbits(16)
            local nlen=readbits(16)
            for i=1,len do emitByte(readbits(8)) end
        elseif typ==1 or typ==2 then
            local lh,lb,dh,db
            if typ==1 then
                lh,lb=fixedLit,fixedLitBits
                dh,db=fixedDist,fixedDistBits
            else
                lh,lb,dh,db=dynamic()
            end

            while true do
                loopCounter = loopCounter + 1
                if loopCounter % 500 == 0 then checkYield() end

                local sym=decode(lh,lb)
                if sym<256 then
                    emitByte(sym)
                elseif sym==256 then
                    break
                elseif sym<=285 then
                    local idx=sym-257+1
                    local len=lengthBase[idx]+(lengthExtra[idx]>0 and readbits(lengthExtra[idx]) or 0)
                    local dsym=decode(dh,db)
                    local distance=distBase[dsym+1]+(distExtra[dsym+1]>0 and readbits(distExtra[dsym+1]) or 0)
                    
                    local start=outLen-distance+1
                    for i=1,len do emitByte(out[start+i-1]) end
                end
            end
        end
    end

    local chunk, parts = {}, {}
    for i=1,outLen do
        chunk[#chunk+1]=string.char(out[i])
        if #chunk>=8192 then parts[#parts+1]=table.concat(chunk); chunk={} end
    end
    if #chunk>0 then parts[#parts+1]=table.concat(chunk) end
    return table.concat(parts)
end

local function mkdirp(path)
    if not path or path == "" then return end
    local current = ""
    for part in path:gmatch("[^/\\]+") do
        current = current == "" and part or (current .. "/" .. part)
        if not isfolder(current) then
            pcall(makefolder, current)
        end
    end
end

local ZipExtract = {}
ZipExtract.__index = ZipExtract

function Unzip(zipPath, outPath)
    assert(type(zipPath)=="string", "ZIP path must be string")
    assert(type(outPath)=="string", "Output path must be string")
    assert(isfile(zipPath), "ZIP file not found: " .. zipPath)

    local self = setmetatable({}, ZipExtract)
    self.zipPath = zipPath
    self.outPath = outPath
    self.percent = 0
    self.totalBytes = 0
    self.isExtracting = false
    self.isEncrypted = false
    self.password = nil
    
    self:_preScan()
    return self
end

function ZipExtract:_preScan()
    local zip = readfile(self.zipPath)
    local pos = 1
    
    while pos <= #zip - 4 do
        local sig = u32(zip, pos)
        if sig == 0x04034B50 then
            local flags = u16(zip, pos + 6)
            if bit.band(flags, 1) ~= 0 then
                self.isEncrypted = true
            end
            
            local compSize = u32(zip, pos + 18)
            local nameLen = u16(zip, pos + 26)
            local extraLen = u16(zip, pos + 28)
            
            self.totalBytes = self.totalBytes + compSize
            pos = pos + 30 + nameLen + extraLen + compSize
        elseif sig == 0x02014B50 or sig == 0x06054B50 then
            break
        else
            pos = pos + 1
        end
    end
end

function ZipExtract:GetExtractionPercent()
    return math.floor(self.percent)
end

function ZipExtract:HasPassword()
    return self.isEncrypted
end

function ZipExtract:EnterPassword(password)
    self.password = tostring(password)
    self:StartExtract()
end

function ZipExtract:StartExtract()
    if self.isExtracting then return end
    self.isExtracting = true
    self.percent = 0

    task.spawn(function()
        local success, err = pcall(function()
            local zip = readfile(self.zipPath)
            local pos = 1
            local processedBytes = 0

            while pos <= #zip - 4 do
                checkYield()

                local sig = u32(zip, pos)
                if sig == 0x04034B50 then
                    local flags = u16(zip, pos + 6)
                    local method = u16(zip, pos + 8)
                    local compSize = u32(zip, pos + 18)
                    local nameLen = u16(zip, pos + 26)
                    local extraLen = u16(zip, pos + 28)

                    if bit.band(flags, 1) ~= 0 and not self.password then
                        error("File requires password")
                    end

                    local nameStart = pos + 30
                    local name = zip:sub(nameStart, nameStart + nameLen - 1)
                    local dataStart = nameStart + nameLen + extraLen
                    local dataEnd = dataStart + compSize - 1
                    local body = zip:sub(dataStart, dataEnd)

                    local safeName = name:gsub("^/+", ""):gsub("%.%.[/\\]", "")
                    local targetPath = self.outPath == "" and safeName or (self.outPath .. "/" .. safeName)
                    targetPath = targetPath:gsub("\\", "/"):gsub("//", "/")

                    if name:sub(-1) == "/" or name:sub(-1) == "\\" then
                        mkdirp(targetPath)
                    else
                        local parentFolder = targetPath:match("^(.*)/")
                        if parentFolder and parentFolder ~= "" then
                            mkdirp(parentFolder)
                        end
                        
                        processedBytes = processedBytes + compSize
                        if self.totalBytes > 0 then
                            self.percent = (processedBytes / self.totalBytes) * 100
                        else
                            self.percent = 100
                        end

                        local result
                        if method == 0 then
                            result = body
                        elseif method == 8 then
                            result = Deflate(body)
                        else
                            result = nil
                        end

                        if result then
                            local s, e = pcall(writefile, targetPath, result)
                            if not s then warn("Failed to write: " .. targetPath .. " | Error: " .. tostring(e)) end
                        end
                    end

                    pos = dataEnd + 1
                elseif sig == 0x02014B50 or sig == 0x06054B50 or sig == 0x06064B50 then
                    break
                else
                    pos = pos + 1
                end
            end
            
            self.percent = 100
            self.isExtracting = false
        end)

        if not success then
            self.isExtracting = false
            warn("ZipExtract Error: " .. tostring(err))
        end
    end)
end

if getgenv then getgenv().Unzip = Unzip end
_G.Unzip = Unzip
