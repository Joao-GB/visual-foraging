% foragingTrlProps
figure; scatter(trl(i).stmPosDva(1,:), trl(i).stmPosDva(2,:))
hold on; plot(eyeMovs.data.filt_lin(1,:), eyeMovs.data.filt_lin(2,:))
figure; scatter(trl(i).stmPosPix(1,:), trl(i).stmPosPix(2,:))
hold on; plot(trlEyeData.coord(1,:), trlEyeData.coord(2,:))