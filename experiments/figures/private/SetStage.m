function SetStage(stageData)
    set(gca,'CameraPosition',stageData.CameraPosition,...
            'CameraTarget',stageData.CameraTarget,...
            'CameraUpVector',stageData.CameraUpVector,...
            'CameraViewAngle',stageData.CameraViewAngle);
    I=findobj(gca,'Type','Light');
    if numel(I)>1
        warning('WarnTests:convertTest','Multiple lights found in the scene.\nUnpredictable result.');
    end
    set(I,'Position',stageData.Position,'Visible',stageData.Visible)   
end
