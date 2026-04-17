%Takes a path and a Concorde image or sinogram filename 
%Path supports '.'. Filename should exclude the .img, .scn, .img.hdr, .scn.hdr suffixes
%read the header and sub-headers. Write each sub-header out to a new file modifying the necessary values. 
%Also write the pixel data (or sinogram data) out to seperate files. 

function mainHdr = splitConcordeFrames(path, filename)

format short g

hdrFileSuffix  = '.scn.hdr';

cd(path);

%fullDataFileName = sprintf('%s\\%s%s', path, filename, dataFileSuffix);
fullHdrFilename  = sprintf('%s\\%s%s', path, filename, hdrFileSuffix);


fid = fopen( fullHdrFilename, 'rt' );
%fidData = fopen( fullDataFileName, 'rt','L' );

title = '';
mainHdr = '';
%read through the file until end of header is reached, copying line by line to a new file
%modifying the elements that need to be changed
while (feof(fid) == 0) & (strcmp(title, 'end_of_header')==0)
    tline = fgetl(fid);
    [title, elements] = strtok(tline); %seperate the title (first word) and the elementss
    %Extract common information 
    if strcmp(title, 'data_type'), DATA_TYPE = str2num(elements);,end
    if strcmp(title, 'x_dimension'), X_DIM = str2num(elements);,end
    if strcmp(title, 'y_dimension'), Y_DIM = str2num(elements);,end
    if strcmp(title, 'z_dimension'), Z_DIM = str2num(elements);,end
    if strcmp(title, 'w_dimension'), W_DIM = str2num(elements);,end

    if strcmp(title, 'total_frames')
        TOTAL_FRAMES = str2num(elements);
    	tline = 'total_frames 1';
    end

    %Set up the array of delta elements. We need this later to calculate sinogram size in bytes
    %We expect eventually to find W_DIM delta_elements
    if strcmp(title, 'delta_elements')
        [segmentNo, segmentDim] = strtok(elements);
        DELTA_ELEMENTS( str2num(segmentNo) + 1) = str2num(segmentDim);
    end

    mainHdr = sprintf('%s%s\n',mainHdr, tline);
end

%------------------------------------------------------------
tic;
disp( sprintf( '%d Starting data load...', toc ));

%Set precision for reading and ensure that the output type, i.e. the array used to store the data
%is the same type as that read using the => syntax. 
switch DATA_TYPE
    case { 1 }         
        precisionIn = 'int8=>int8';,
        precisionOut = 'int8';,
    case { 2 } 
        precisionIn = 'int16=>int16';,
        precisionOut = 'int16';,
    case { 3 } 
        precisionIn = 'int32=>int32';,
        precisionOut = 'int32';,
    case { 4 } 
        precisionIn = 'float32=>float32';,
        precisionOut = 'float32';,
    otherwise 
        disp('Data format unknown or not implemented.')
end

%The number of data elements in an individual frame. X x Y x Zw over all segments W where Z varies per segment. 
frameSize = sum(X_DIM * Y_DIM * DELTA_ELEMENTS);

%frameData = zeros( 1,frameSize );
%Write a new sub-header file for each sub-header, changing the frame number to 0 as all files will only have 1 sub-header
for frameCt = 1:TOTAL_FRAMES
    subHdr = '';
    disp( sprintf( '%f Processing frame number %i', toc, frameCt ) ); 
    
    %Create each sub sinogram in a new folder numbered sequentially 
    %writePath = sprintf('.\\input\\%i', frameCt-1);
    %writePathOut = sprintf('.\\output\\%i', frameCt-1);
    %mkdir(writePath); 
    %mkdir(writePathOut);
    %subHdrFilename  = sprintf('%s\\%s%s', writePath, filename, hdrFileSuffix);
    %subDataFilename = sprintf('%s\\%s%s', writePath, filename,
    %dataFileSuffix);
    
    subHdrFilename  = sprintf('%s%s%s%s', filename,'_',num2str(frameCt-1), hdrFileSuffix);
    
   fidSubHdr = fopen( subHdrFilename, 'w' );

    %Form the new subheader
    title = '';
    while (feof(fid) == 0) & (strcmp(title, 'end_of_header')==0)
        tline = fgetl(fid);
        [title, elements] = strtok(tline); %seperate the title (first word) and the elements
        if strcmp(title, 'frame')
	    FRAME(frameCt, 1) = str2num(elements);
            tline = 'frame 0';
        end;
	%make sure the data pointer is pointing to the start of the file 
	if strcmp(title, 'data_file_pointer')
            tline = 'data_file_pointer 0 0';
        end

	%Prepare the subheader in memory and write it to file
        subHdr = sprintf('%s%s\n',subHdr, tline);

    end

    %Write the main header and the new sub-header to file
    fprintf( fidSubHdr, '%s%s', mainHdr, subHdr );
    fclose( fidSubHdr );


%     %Following code commented out since Matlab natively only handles 32 bit references to file data, which is ~4GB
%    disp( sprintf('%f Reading frame data ...', toc ) );
%    [frameData, elementsRead] = fread(fidData, frameSize, precisionIn);
%    disp( sprintf( '%f Read %d bytes, file position now %d, Writing frame data ...', toc, elementsRead, ftell(fidData)  ) );
%    fwrite( fidSubData, frameData, precisionOut );
%    disp( sprintf( '%f Frame data written.', toc ) );
%    fclose( fidSubData ); 
%    clear frameData;  
end

fclose(fid);
%fclose(fidData);


% disp('Creating script for moving chunked files to correct locations ... ');
% disp(sprintf('(Script assumes that files have been named %s%s.00n, where n runs from 1 to total_frames)', filename, dataFileSuffix));
% fidScript = fopen('copy_sub_sinograms.bat', 'w');
% 
% for i=0:TOTAL_FRAMES-1
%     fprintf(fidScript, 'mv .\\%s%s.%03i input\\%i\\%s%s\n', filename, dataFileSuffix, i, i, filename, dataFileSuffix);
% end 
% 
% fclose(fidScript);

disp('Finished creating sub-headers.');
% %disp( sprintf('Now chunk the data file in blocks of %d Bytes!', frameSize * dcsBytesForType(precisionOut) ));
% disp('Then run the script copy_sub_sinograms.bat which will copy the sub-sinograms into the right folders for Condor');






