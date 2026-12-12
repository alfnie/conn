function answ=conn_menu_inputlist(values,colnames,rownames,titlestr)
% internal fcn
% newvalues=conn_menu_inputlist(oldvalues) allows users to edit values using a simple GUI
%

if nargin<4||isempty(titlestr), titlestr='Edit individual values'; end
if nargin<3||isempty(rownames), if size(values,1)>1, rownames='Row'; else rownames={''}; end; end
if ischar(rownames), rownames=arrayfun(@(n)sprintf('%s %d',rownames,n),1:size(values,1),'uni',0); end
if nargin<2||isempty(colnames), colnames='Column'; end
if ischar(colnames), colnames=arrayfun(@(n)sprintf('%s %d',colnames,n),1:size(values,2),'uni',0); end
global CONN_gui;

%if all(ismember(values(~isnan(values)),[0,1])), values=logical(values); end
hfig=conn_figure('units','norm','position',[.3 .3 .5 .10+min(.5,.025*max(1,size(values,1)))],'color',1*[1 1 1],'name',titlestr,'numbertitle','off','menubar','none');
hpan=uipanel(hfig,'units','norm','position',[.1 .3 .8 .6],'bordertype','none');
set(hpan,'units','pixels'); c=get(hpan,'position'); set(hpan,'units','norm');
htab=uitable(hpan,'Data',values,'ColumnName',colnames,'RowName',rownames,'ColumnEditable',true(1,size(values,2)),'position',[-4 -4 c(3)+8 c(4)+8],'units','norm');
uicontrol(hfig,'style','pushbutton','string','Ok','units','norm','position',[.1,.01,.38,.25],'callback','set(gcbf,''userdata'',true); uiresume','fontsize',8+CONN_gui.font_offset);
uicontrol(hfig,'style','pushbutton','string','Cancel','units','norm','position',[.51,.01,.38,.25],'callback','delete(gcbf)','fontsize',8+CONN_gui.font_offset);
uiwait(hfig);
if ishandle(hfig)
    answ=htab.Data;
    delete(hfig);
else answ=[];
end
end
